"""Coupled transient laminar flow + energy (buoyantPimpleFoam with g = 0, rhoConst) on a voxel case,
periodic H1 temperature via fixedJump (-> energyJump on h). Constant body force drives the flow."""
import re, shutil
from pathlib import Path
import numpy as np
import voxfoam as vf

def setup(case, rho, cp, mu, k, Fx, gamma, Lx, t_end, dt, write_int, maxCo=0.8, U0=None, ddt="backward",
          div_U="Gauss linear", div_h="Gauss linearUpwind grad(h)"):
    case = Path(case)
    pt = vf.patches(case)
    xw = vf._wall_face_x(case)
    def bfield(kind):
        L = []
        for nm, (ty, nf) in pt.items():
            if kind == "T" and nm == "x0":
                L.append(f"    x0 {{ type fixedJump; patchType cyclic; jump uniform {gamma * Lx}; value uniform 300; }}")
            elif kind == "T" and nm == "x1":
                L.append("    x1 { type fixedJump; patchType cyclic; value uniform 300; }")
            elif ty in ("cyclic", "empty"):
                L.append(f"    {nm} {{ type {ty}; }}")
            elif kind == "U":
                L.append(f"    {nm} {{ type noSlip; }}")
            elif kind == "p_rgh":
                L.append(f"    {nm} {{ type fixedFluxPressure; value uniform 1e5; }}")
            elif kind == "p":
                L.append(f"    {nm} {{ type calculated; value uniform 1e5; }}")
            elif kind == "T":
                if nm in xw:
                    vals = " ".join(f"{300 + gamma * x:.12g}" for x in xw[nm])
                    L.append(f"    {nm} {{ type fixedValue; value nonuniform List<scalar> {len(xw[nm])} ({vals}); }}")
                else:
                    L.append(f"    {nm} {{ type fixedValue; value uniform 300; }}")
        return "boundaryField\n{\n" + "\n".join(L) + "\n}\n"
    z = case / "0"
    z.mkdir(exist_ok=True)
    if U0 is None:
        vf.ffile(z / "U", "volVectorField", "U", "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n" + bfield("U"))
    else:   # keep provided internal field text
        txt = Path(U0).read_text()
        m = re.search(r"internalField[\s\S]*?\n\)\n;", txt) or re.search(r"internalField[^;]*;", txt)
        vf.ffile(z / "U", "volVectorField", "U", "dimensions [0 1 -1 0 0 0 0];\n" + m.group(0) + "\n" + bfield("U"))
    V, C = vf.cell_geometry(case)
    Ti = 300 + gamma * C[:, 0]
    vf.ffile(z / "T", "volScalarField", "T", "dimensions [0 0 0 1 0 0 0];\ninternalField nonuniform List<scalar> %d\n(\n%s\n)\n;\n"
             % (len(Ti), "\n".join(f"{v:.12g}" for v in Ti)) + bfield("T"))
    vf.ffile(z / "p_rgh", "volScalarField", "p_rgh", "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 1e5;\n" + bfield("p_rgh"))
    vf.ffile(z / "p", "volScalarField", "p", "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 1e5;\n" + bfield("p"))
    Pr = mu * cp / k
    RT = 1500.0 ** 2          # water: psi = 1/c^2, c = 1500 m/s
    vf.ffile(case / "constant/thermophysicalProperties", "dictionary", "thermophysicalProperties", f"""
thermoType {{ type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectFluid; specie specie; energy sensibleEnthalpy; }}
mixture {{ specie {{ molWeight 18.0153; }} equationOfState {{ R {RT / 300.0}; rho0 {rho - 1e5 / RT}; }} thermodynamics {{ Cp {cp}; Hf 0; }} transport {{ mu {mu}; Pr {Pr}; }} }}
""")
    vf.ffile(case / "constant/g", "uniformDimensionedVectorField", "g", "dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n")
    vf.ffile(case / "constant/turbulenceProperties", "dictionary", "turbulenceProperties", "simulationType laminar;\n")
    vf.ffile(case / "constant/fvOptions", "dictionary", "fvOptions", f"""
momentumSource {{ type vectorSemiImplicitSource; active yes;
  vectorSemiImplicitSourceCoeffs {{ selectionMode all; volumeMode specific; injectionRateSuSp {{ U (({Fx} 0 0) 0); }} }} }}
""")
    for f in ("transportProperties",):
        p = case / "constant" / f
        if p.exists():
            p.unlink()
    vf.ffile(case / "system/controlDict", "dictionary", "controlDict", f"""application buoyantPimpleFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime {t_end}; deltaT {dt};
adjustTimeStep yes; maxCo {maxCo}; maxDeltaT {10 * dt};
writeControl adjustableRunTime; writeInterval {write_int}; purgeWrite 0;
writeFormat ascii; writePrecision 10; writeCompression off; timeFormat general; timePrecision 8; runTimeModifiable true;
""")
    vf.ffile(case / "system/fvSchemes", "dictionary", "fvSchemes", f"""
ddtSchemes {{ default {ddt}; }}
gradSchemes {{ default Gauss linear; }}
divSchemes {{ default none; div(phi,U) {div_U}; div(phi,h) {div_h}; div(phi,K) Gauss linear;
  div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }}
laplacianSchemes {{ default Gauss linear corrected; }}
interpolationSchemes {{ default linear; }}
snGradSchemes {{ default corrected; }}
""")
    vf.ffile(case / "system/fvSolution", "dictionary", "fvSolution", """
solvers
{
    "rho.*" { solver diagonal; }
    p_rgh { solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.01; }
    p_rghFinal { solver GAMG; smoother GaussSeidel; tolerance 1e-9; relTol 0; }
    "(U|h)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.01; }
    "(U|h)Final" { solver PBiCGStab; preconditioner DILU; tolerance 1e-11; relTol 0; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 1e5; }
""")

def read_snap(case, t, gamma, Tw0=300.0):
    U = vf._read_internal(Path(case) / t / "U", True)
    T = vf._read_internal(Path(case) / t / "T", False)
    return U, T

def nondim_snap(case, t, rho, cp, mu, k, Fx, gamma, Vbox, Aw, Vf):
    V, C = vf.cell_geometry(case)
    U, T = read_snap(case, t, gamma)
    ux = U[:, 0]
    Qx = np.sum(ux * V)
    phi = Vf / Vbox
    um = Qx / Vbox / phi
    Dh = 4 * Vf / Aw
    theta_b = np.sum(ux * (T - 300 - gamma * C[:, 0]) * V) / Qx
    q = rho * cp * gamma * Qx / Aw
    return dict(t=float(t), Re=rho * um * Dh / mu, f=2 * Fx * Dh / (rho * um ** 2), Nu=q / abs(theta_b) * Dh / k,
                um=um, q=q, theta_b=theta_b)
