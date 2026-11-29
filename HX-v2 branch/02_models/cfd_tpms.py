"""Periodic unit-cell CFD of TPMS labyrinths: f(Re) and Nu_H1(Re, Pr).
usage: python3 cfd_tpms.py <kind> <phi> <N> <Re1,Re2,...> [Pr1,Pr2,...]
Results appended to cfd/tpms/<kind>_phi<phi>_N<N>.json
"""
import sys, json, time
import numpy as np
from pathlib import Path
import voxfoam as vf
import tpms

RHO, CP = 995.6, 4180.0
NU = 8.005e-7                    # m2/s (water ~30 C); Pr is set through DT = NU/Pr
A_CELL = 6e-3                    # unit cell size used in the CFD [m] (results are dimensionless)
GAMMA = 50.0
ROOT = Path("/home/claude/hxv2/cfd/tpms")

def main(kind, phi, N, Res, Prs):
    ROOT.mkdir(parents=True, exist_ok=True)
    c = tpms.c_for_porosity(kind, phi)
    geo = tpms.labyrinth_geometry(kind, c, A_CELL)
    Vbox = A_CELL ** 3
    Vf_true, Aw_true, Dh = geo["phi"] * Vbox, geo["Sv"] * Vbox, geo["Dh"]
    tag = f"{kind}_phi{phi:.2f}_N{N}"
    case = ROOT / tag
    out = ROOT / f"{tag}.json"
    results = json.loads(out.read_text()) if out.exists() else []
    if not (case / "constant/polyMesh/faces").exists():
        fluid = tpms.voxel_fluid(kind, c, N)
        vf.write_mesh_case(case, (A_CELL,) * 3, (N, N, N), {"x": "cyclic", "y": "cyclic", "z": "cyclic"}, ~fluid)
        vf.build_mesh(case)
        first = True
    else:
        first = False
    iters_done = int(float(vf.latest_time(case))) if not first else 0
    done = {(round(r["Re_target"], 3), r["Pr"]) for r in results}
    theta_prev, Pr_prev = None, None
    for Re in Res:
        if all((round(Re, 3), Pr) in done for Pr in Prs):
            print(f"{tag} Re={Re} already done", flush=True)
            continue
        Ubar = Re * NU / Dh
        t0 = time.time()
        vf.write_flow(case, NU, Ubar, iters_done + 6000)
        if not first:
            # restart: keep existing U/p at latest time; write_flow rewrote 0/ only
            pass
        vf.run_flow(case)
        first = False
        iters_done = int(float(vf.latest_time(case)))
        ff = vf.flow_fields(case)
        tflow = time.time() - t0
        for Pr in Prs:
            DT = NU / Pr
            k = DT * RHO * CP
            t1 = time.time()
            if (round(Re, 3), Pr) in done:
                continue
            th0 = None if theta_prev is None else theta_prev * (Pr / Pr_prev) ** 0.8
            T, hs = vf.solve_heat(case, DT, GAMMA, A_CELL, tag=f"Re{Re:g}_Pr{Pr:g}", max_steps=6000, res_tol=1e-8,
                                  theta_init=th0)
            theta_prev, Pr_prev = T - GAMMA * ff["C"][:, 0], Pr
            r = vf.nondim(ff, T, RHO, NU, k, CP, GAMMA, Vbox, Aw_true, Vf_true)
            r.update(kind=kind, phi_target=phi, c=c, N=N, Re_target=Re, Pr=Pr, a=A_CELL, Sv=geo["Sv"],
                     heat_steps=hs["steps"], heat_converged=hs["converged"], t_flow=tflow, t_heat=time.time() - t1)
            results.append(r)
            out.write_text(json.dumps(results, indent=1, default=float))
            print(f"{tag} Re={r['Re']:.1f} Pr={Pr} f={r['f']:.4g} fRe={r['fRe']:.1f} Nu={r['Nu']:.3f} "
                  f"flow_it={r['iters']} heat_steps={hs['steps']} conv={hs['converged']} "
                  f"t_flow={tflow:.0f}s t_heat={time.time()-t1:.0f}s", flush=True)

if __name__ == "__main__":
    kind, phi, N = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    Res = [float(v) for v in sys.argv[4].split(",")]
    Prs = [float(v) for v in sys.argv[5].split(",")] if len(sys.argv) > 5 else [5.0]
    main(kind, phi, N, Res, Prs)
