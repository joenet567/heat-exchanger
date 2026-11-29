"""Validation of the voxel periodic-cell CFD method against exact laminar solutions.
  plates: parallel-plate channel, walls aligned with the mesh  -> fRe = 96, Nu_H1 = 8.235 (Dh = 2H)
  pipe:   circular duct, staircase (voxel) walls, 3 resolutions -> fRe = 64, Nu_H1 = 48/11 = 4.364
"""
import sys, json, numpy as np
from pathlib import Path
import voxfoam as vf

RHO, CP, MU, K = 995.6, 4180.0, 7.97e-4, 0.614     # water ~30 C (Pr = 5.43)
NU, DT = MU / RHO, K / (RHO * CP)
OUT = Path("/home/claude/hxv2/cfd/validation")
GAMMA = 50.0

def run(case, L, n, ptypes, solid, Ubar, Vf_true, Aw_true, iters, jump_sign=1.0):
    vf.write_mesh_case(case, L, n, ptypes, solid)
    vf.build_mesh(case)
    vf.write_flow(case, NU, Ubar, iters)
    vf.run_flow(case)
    ff = vf.flow_fields(case)
    T, hs = vf.solve_heat(case, DT, GAMMA, L[0], jump_sign=jump_sign)
    r = vf.nondim(ff, T, RHO, NU, K, CP, GAMMA, L[0] * L[1] * L[2], Aw_true, Vf_true)
    r.update(heat_steps=hs['steps'], heat_converged=hs['converged'])
    r["case"] = Path(case).name
    return r

def plates(Re=100.0, ny=32, jump_sign=1.0):
    H, Lx, Lz = 4e-3, 20e-3, 0.5e-3
    n = (4, ny, 2)
    um = Re * NU / (2 * H)
    r = run(OUT / f"plates_ny{ny}", (Lx, H, Lz), n, {"x": "cyclic", "y": "wall", "z": "cyclic"},
            np.zeros(n, bool), um, Lx * H * Lz, 2 * Lx * Lz, 3000, jump_sign)
    r.update(exact_fRe=96.0, exact_Nu=8.2353)
    return r

def pipe(Re=100.0, res=16):
    D = 4e-3
    d = D / res
    nyz, nx = res + 2, 4
    Lx, Lyz = 10e-3, nyz * d
    xc = (np.arange(nyz) + 0.5) * d - Lyz / 2
    Y, Z = np.meshgrid(xc, xc, indexing="ij")
    fluid2 = Y ** 2 + Z ** 2 < (D / 2) ** 2
    solid = np.broadcast_to(~fluid2[None, :, :], (nx, nyz, nyz)).copy()
    um = Re * NU / D
    r = run(OUT / f"pipe_res{res}", (Lx, Lyz, Lyz), (nx, nyz, nyz), {"x": "cyclic", "y": "wall", "z": "wall"},
            solid, um, np.pi * D ** 2 / 4 * Lx, np.pi * D * Lx, 6000)
    r.update(exact_fRe=64.0, exact_Nu=48 / 11)
    return r

if __name__ == "__main__":
    which = sys.argv[1]
    if which == "plates":
        r = plates(jump_sign=float(sys.argv[2]) if len(sys.argv) > 2 else 1.0)
    else:
        r = pipe(res=int(sys.argv[2]))
    print(json.dumps(r, indent=1, default=float))
    (OUT / f"{r['case']}.json").write_text(json.dumps(r, indent=1, default=float))
