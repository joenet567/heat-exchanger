"""Transient (unsteady laminar) periodic unit-cell runs above the steady-flow onset.
usage: python3 run_transient.py <kind> <phi> <N> <Re1,Re2,...>
Each Re: pimpleFoam (backward, central differencing, maxCo 0.8) for ~10 flow-through times,
initialised from the previous solution; then transient_post (time-mean f, mean-flow and frozen Nu)."""
import sys, re, shutil, json
from pathlib import Path
import numpy as np
import voxfoam as vf, tpms, transient_post

NU, A_CELL = 8.005e-7, 6e-3
ROOT = Path("/home/claude/hxv2/cfd/tpms")

def setup_case(kind, phi, N, Re, init_U=None, n_ft=10):
    c = tpms.c_for_porosity(kind, phi)
    geo = tpms.labyrinth_geometry(kind, c, A_CELL)
    case = ROOT / f"tr_{kind}_phi{phi:.2f}_N{N}_Re{Re:g}"
    if case.exists():
        shutil.rmtree(case)
    fluid = tpms.voxel_fluid(kind, c, N)
    vf.write_mesh_case(case, (A_CELL,) * 3, (N, N, N), {"x": "cyclic", "y": "cyclic", "z": "cyclic"}, ~fluid)
    vf.build_mesh(case)
    Ubar = Re * NU / geo["Dh"]
    vf.write_flow(case, NU, Ubar, 1)          # writes 0/U, 0/p, transportProperties, fvOptions, schemes
    if init_U is not None:
        U0 = init_U * (Ubar / max(np.mean(init_U[:, 0]), 1e-12))
        txt = (case / "0/U").read_text()
        head, tail = txt.split("internalField", 1)
        tail = tail.split(";", 1)[1]
        body = "\n".join(f"({a:.8g} {b:.8g} {c_:.8g})" for a, b, c_ in U0)
        (case / "0/U").write_text(head + f"internalField nonuniform List<vector> {len(U0)}\n(\n{body}\n)\n;" + tail)
    t_ft = A_CELL / Ubar
    t_end = n_ft * t_ft
    vf.ffile(case / "system/controlDict", "dictionary", "controlDict", f"""application pimpleFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime {t_end:.6g}; deltaT {0.2 * 0.125e-3 / Ubar:.4g};
adjustTimeStep yes; maxCo 0.8;
writeControl adjustableRunTime; writeInterval {t_end / 10:.6g}; purgeWrite 0;
writeFormat ascii; writePrecision 10; writeCompression off; timeFormat general; timePrecision 8; runTimeModifiable true;
""")
    sch = (case / "system/fvSchemes").read_text().replace("ddtSchemes { default steadyState; }", "ddtSchemes { default backward; }")
    sch = sch.replace("div(phi,U)      bounded Gauss linearUpwind grad(U);", "div(phi,U)      Gauss linear;")
    (case / "system/fvSchemes").write_text(sch)
    vf.ffile(case / "system/fvSolution", "dictionary", "fvSolution", """
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.01; }
    pFinal { solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0; }
    "(U|UFinal)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
""")
    return case, t_end

def main(kind, phi, N, Res, n_ft=10):
    init = None
    results = []
    for Re in Res:
        case, t_end = setup_case(kind, phi, N, Re, init, n_ft)
        vf.sh("pimpleFoam", case, "log.pimpleFoam")
        last = vf.latest_time(case)
        init = vf._read_internal(case / last / "U", True)
        r = transient_post.main(case, phi, 0.5 * t_end, kind)
        results.append(r)
        out = ROOT / f"transient_{kind}_phi{phi:.2f}_N{N}.json"
        prev = json.loads(out.read_text()) if out.exists() else []
        prev = [p for p in prev if abs(p["Re"] - r["Re"]) / r["Re"] > 0.05] + [r]
        out.write_text(json.dumps(prev, indent=1))

if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), [float(v) for v in sys.argv[4].split(",")],
         int(sys.argv[5]) if len(sys.argv) > 5 else 10)
