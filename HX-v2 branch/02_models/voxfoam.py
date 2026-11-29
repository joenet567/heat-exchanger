"""voxfoam: periodic unit-cell CFD (laminar flow + heat transfer) on voxel meshes with OpenFOAM v1912.

Method (streamwise-periodic fully developed flow, Patankar, Liu & Sparrow 1977):
  * Flow: steady incompressible laminar Navier-Stokes, periodic in all cyclic directions, driven by a uniform
    body force F_x [N/m^3] (equivalent mean pressure gradient), added with vectorSemiImplicitSource.
  * Heat: periodic H1 condition (axially uniform heat input, peripherally uniform wall temperature).
    T = gamma*x + theta, theta periodic, theta = 0 on walls. The theta equation
        rho cp u.grad(theta) - k lap(theta) = -rho cp gamma u_x
    is obtained with buoyantSimpleFoam, whose enthalpy equation carries the source rho*(U & g):
    set g = (-cp*gamma, 0, 0). With rhoConst, gravity has no effect on the momentum equation.
  * Mesh: Cartesian voxels (blockMesh) with solid voxels removed (topoSet fieldToCell + subsetMesh).
    Staircase walls -> first-order wall-position error; quantified with grid refinement.
Outputs (per run): Re, Darcy f, Nu (H1), based on the TRUE geometry's hydraulic diameter and wall area.
"""
import os, re, subprocess, json, time, shutil
from pathlib import Path
import numpy as np
from scipy import ndimage

HDR = """FoamFile
{{
    version     2.0;
    format      ascii;
    class       {cls};
    object      {obj};
}}
"""

def ffile(path, cls, obj, body):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(HDR.format(cls=cls, obj=obj) + body)

# --------------------------------------------------------------------------------------------- geometry
def largest_periodic_component(fluid, periodic=(True, True, True)):
    """Keep only the largest 6-connected fluid component, with periodic wrap on the given axes."""
    lab, n = ndimage.label(fluid)
    if n <= 1:
        return fluid
    parent = np.arange(n + 1)
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for ax, per in enumerate(periodic):
        if not per:
            continue
        a = np.take(lab, 0, axis=ax).ravel()
        b = np.take(lab, -1, axis=ax).ravel()
        m = (a > 0) & (b > 0)
        for i, j in set(zip(a[m].tolist(), b[m].tolist())):
            ri, rj = find(i), find(j)
            if ri != rj:
                parent[ri] = rj
    roots = np.array([find(i) for i in range(n + 1)])
    sizes = np.bincount(roots[lab.ravel()], minlength=n + 1)
    sizes[0] = 0
    keep = np.argmax(sizes)
    return roots[lab] == keep

# --------------------------------------------------------------------------------------------- case writing
def write_mesh_case(case, L, n, patch_types, solid):
    """L=(Lx,Ly,Lz) [m], n=(nx,ny,nz), patch_types: dict axis 'x'|'y'|'z' -> 'cyclic'|'wall'|'empty'.
    solid: bool array (nx,ny,nz), True = solid voxel (removed)."""
    case = Path(case)
    if case.exists():
        shutil.rmtree(case)
    (case / "system").mkdir(parents=True)
    (case / "constant").mkdir()
    (case / "0").mkdir()
    Lx, Ly, Lz = L
    nx, ny, nz = n
    fc = {"x0": "(0 4 7 3)", "x1": "(1 2 6 5)", "y0": "(0 1 5 4)", "y1": "(3 7 6 2)",
          "z0": "(0 3 2 1)", "z1": "(4 5 6 7)"}
    bnd = []
    for ax in "xyz":
        t = patch_types[ax]
        for side, other in (("0", "1"), ("1", "0")):
            nm = ax + side
            if t == "cyclic":
                bnd.append(f"    {nm} {{ type cyclic; neighbourPatch {ax}{other}; faces ({fc[nm]}); }}")
            else:
                bnd.append(f"    {nm} {{ type {t}; faces ({fc[nm]}); }}")
    bnd.append("    walls { type wall; faces (); }")
    ffile(case / "system/blockMeshDict", "dictionary", "blockMeshDict", f"""
scale 1;
vertices ( (0 0 0) ({Lx} 0 0) ({Lx} {Ly} 0) (0 {Ly} 0) (0 0 {Lz}) ({Lx} 0 {Lz}) ({Lx} {Ly} {Lz}) (0 {Ly} {Lz}) );
blocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1) );
edges ();
boundary
(
{chr(10).join(bnd)}
);
mergePatchPairs ();
""")
    ffile(case / "system/controlDict", "dictionary", "controlDict",
          "application buoyantSimpleFoam;\nstartFrom latestTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\n"
          "deltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\npurgeWrite 0;\nwriteFormat ascii;\n"
          "writePrecision 10;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 8;\nrunTimeModifiable true;\n")
    ffile(case / "system/fvSchemes", "dictionary", "fvSchemes",
          "ddtSchemes { default steadyState; }\ngradSchemes { default Gauss linear; }\n"
          "divSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\n"
          "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n")
    ffile(case / "system/fvSolution", "dictionary", "fvSolution", "solvers {}\n")
    # solid indicator, blockMesh cell order: i fastest, then j, then k
    vals = solid.transpose(2, 1, 0).ravel().astype(np.int8)
    body = ("dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar>\n" + str(vals.size) + "\n(\n"
            + "\n".join(map(str, vals.tolist())) + "\n)\n;\nboundaryField\n{\n"
            + '    ".*" { type zeroGradient; }\n    #includeEtc "caseDicts/setConstraintTypes"\n}\n')
    ffile(case / "0/solid", "volScalarField", "solid", body)
    np.savez(case / "voxels.npz", solid=solid, L=np.array(L, float), n=np.array(n))
    ffile(case / "system/topoSetDict", "dictionary", "topoSetDict", """
actions
(
    {
        name    fluidCells;
        type    cellSet;
        action  new;
        source  fieldToCell;
        sourceInfo { field solid; min -0.5; max 0.5; }
    }
);
""")

FOAM_ENV = "source /usr/share/openfoam/etc/bashrc > /dev/null 2>&1; "

def sh(cmd, case, log):
    with open(Path(case) / log, "w") as f:
        r = subprocess.run(["bash", "-c", FOAM_ENV + cmd], cwd=case, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise RuntimeError(f"{cmd} failed in {case}, see {log}")

def build_mesh(case):
    sh("blockMesh", case, "log.blockMesh")
    sh("topoSet", case, "log.topoSet")
    sh("subsetMesh fluidCells -patch walls -overwrite", case, "log.subsetMesh")
    sh("checkMesh", case, "log.checkMesh")
    # remove leftover sets/solid field
    for p in [Path(case) / "0/solid", Path(case) / "constant/polyMesh/sets"]:
        if p.is_dir():
            shutil.rmtree(p)
        elif p.exists():
            p.unlink()

def patches(case):
    txt = (Path(case) / "constant/polyMesh/boundary").read_text()
    out = {}
    for m in re.finditer(r"\n\s*(\w+)\s*\n\s*\{([^}]*)\}", txt):
        nm, blk = m.group(1), m.group(2)
        t = re.search(r"\btype\s+(\w+);", blk)
        nf = re.search(r"nFaces\s+(\d+);", blk)
        if t:
            out[nm] = (t.group(1), int(nf.group(1)) if nf else 0)
    return out

def _bf(case, wall_entry, extra=None):
    """boundaryField text: constraint patches keep their type, wall-type patches get wall_entry.
    extra: dict patch -> entry text overriding the default (for jump cyclics)."""
    pt = patches(case)
    lines = []
    for nm, (t, nf) in pt.items():
        if extra and nm in extra:
            lines.append(f"    {nm} {{ {extra[nm]} }}")
        elif t in ("cyclic", "empty", "symmetry", "symmetryPlane"):
            lines.append(f"    {nm} {{ type {t}; }}")
        else:
            lines.append(f"    {nm} {{ {wall_entry} }}")
    return "boundaryField\n{\n" + "\n".join(lines) + "\n}\n"

def write_flow(case, nu, Ubar, iters):
    """simpleFoam, laminar, periodic, mean velocity Ubar [m/s] (interstitial, mesh-fluid-volume average)
    imposed by meanVelocityForce."""
    case = Path(case)
    ffile(case / "0/U", "volVectorField", "U",
          f"dimensions [0 1 -1 0 0 0 0];\ninternalField uniform ({Ubar} 0 0);\n" + _bf(case, "type noSlip;"))
    ffile(case / "0/p", "volScalarField", "p",
          "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n" + _bf(case, "type zeroGradient;"))
    ffile(case / "constant/transportProperties", "dictionary", "transportProperties",
          f"transportModel Newtonian;\nnu {nu};\n")
    ffile(case / "constant/turbulenceProperties", "dictionary", "turbulenceProperties", "simulationType laminar;\n")
    ffile(case / "constant/fvOptions", "dictionary", "fvOptions", f"""
momentumSource
{{
    type            meanVelocityForce;
    active          yes;
    meanVelocityForceCoeffs
    {{
        selectionMode   all;
        fields          (U);
        Ubar            ({Ubar} 0 0);
    }}
}}
""")
    ffile(case / "system/controlDict", "dictionary", "controlDict",
          f"application simpleFoam;\nstartFrom latestTime;\nstartTime 0;\nstopAt endTime;\nendTime {iters};\n"
          f"deltaT 1;\nwriteControl timeStep;\nwriteInterval {iters};\npurgeWrite 0;\nwriteFormat ascii;\n"
          "writePrecision 12;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 8;\nrunTimeModifiable true;\n")
    ffile(case / "system/fvSchemes", "dictionary", "fvSchemes", """
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      bounded Gauss linearUpwind grad(U);
    div(phi,T)      bounded Gauss linearUpwind grad(T);
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    ffile(case / "system/fvSolution", "dictionary", "fvSolution", """
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-10; relTol 0.01; }
    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-11; relTol 0.05; }
    T { solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }
}
SIMPLE
{
    momentumPredictor yes;
    nNonOrthogonalCorrectors 0;
    consistent      yes;
    pRefCell        0;
    pRefValue       0;
    residualControl { U 1e-7; }
}
relaxationFactors
{
    equations { U 0.9; ".*" 0.9; }
}
""")

def run_flow(case):
    sh("simpleFoam", case, "log.simpleFoam")

def _read_list(path, kind):
    txt = Path(path).read_text()
    m = re.search(r"\n(\d+)\s*\n\(", txt)
    n = int(m.group(1))
    body = txt[m.end():txt.rindex(")")]
    if kind == "points":
        return np.array(body.replace("(", " ").replace(")", " ").split(), float).reshape(n, 3)
    if kind == "faces":   # all quads on voxel meshes: '4(a b c d)'
        toks = body.replace("(", " ").replace(")", " ").split()
        arr = np.array(toks, int).reshape(n, 5)
        assert np.all(arr[:, 0] == 4)
        return arr[:, 1:]
    raise ValueError(kind)

def boundary_info(case):
    txt = (Path(case) / "constant/polyMesh/boundary").read_text()
    out = {}
    for m in re.finditer(r"\n\s*(\w+)\s*\n\s*\{([^}]*)\}", txt):
        blk = m.group(2)
        t = re.search(r"\btype\s+(\w+);", blk)
        nf = re.search(r"nFaces\s+(\d+);", blk)
        sf = re.search(r"startFace\s+(\d+);", blk)
        if t and nf and sf:
            out[m.group(1)] = (t.group(1), int(nf.group(1)), int(sf.group(1)))
    return out

def _wall_face_x(case, t=None):
    """x-coordinate of the centre of every face of each wall-type patch (from constant/polyMesh)."""
    pm = Path(case) / "constant/polyMesh"
    P = _read_list(pm / "points", "points")
    F = _read_list(pm / "faces", "faces")
    out = {}
    for nm, (ty, nf, sf) in boundary_info(case).items():
        if ty in ("cyclic", "empty") or nf == 0:
            continue
        out[nm] = P[F[sf:sf + nf]].mean(axis=1)[:, 0]
    return out

def cell_geometry(case):
    """Cell volumes and centres of the subsetted voxel mesh (order preserved by subsetMesh)."""
    d = np.load(Path(case) / "voxels.npz")
    solid, L, n = d["solid"], d["L"], d["n"]
    dx = L / n
    fluid_lin = np.flatnonzero(~solid.transpose(2, 1, 0).ravel())   # blockMesh order (i fastest)
    i = fluid_lin % n[0]
    j = (fluid_lin // n[0]) % n[1]
    k = fluid_lin // (n[0] * n[1])
    C = np.stack([(i + 0.5) * dx[0], (j + 0.5) * dx[1], (k + 0.5) * dx[2]], axis=1)
    V = np.full(len(C), dx.prod())
    return V, C

def solve_heat(case, DT, gamma, Lx, jump_sign=1.0, tag="T", max_steps=4000, res_tol=1e-9, inner_rel=0.05,
               theta_init=None):
    """Periodic H1 temperature on the frozen flow at the latest time.
    T(x+Lx) = T(x) + gamma*Lx via fixedJump on the x cyclics; wall T = gamma*x (peripherally uniform)."""
    case = Path(case)
    t0 = latest_time(case)
    tf = str(int(float(t0)))
    xw = _wall_face_x(case, tf)
    extra = {
        "x0": f"type fixedJump; patchType cyclic; jump uniform {jump_sign * gamma * Lx}; value uniform 0;",
        "x1": "type fixedJump; patchType cyclic; value uniform 0;",
    }
    lines = []
    for nm, (ty, nf) in patches(case).items():
        if nm in extra:
            lines.append(f"    {nm} {{ {extra[nm]} }}")
        elif ty in ("cyclic", "empty"):
            lines.append(f"    {nm} {{ type {ty}; }}")
        elif nm in xw:
            vals = " ".join(f"{gamma * x:.12g}" for x in xw[nm])
            lines.append(f"    {nm} {{ type fixedValue; value nonuniform List<scalar> {len(xw[nm])} ({vals}); }}")
        else:
            lines.append(f"    {nm} {{ type fixedValue; value uniform 0; }}")
    if theta_init is not None:
        V, C = cell_geometry(case)
        Ti = gamma * C[:, 0] + theta_init
        internal = "internalField nonuniform List<scalar> %d\n(\n%s\n)\n;\n" % (len(Ti), "\n".join(f"{v:.12g}" for v in Ti))
    else:
        internal = "internalField uniform 0;\n"
    ffile(case / tf / "T", "volScalarField", "T",
          "dimensions [0 0 0 1 0 0 0];\n" + internal + "boundaryField\n{\n" + "\n".join(lines) + "\n}\n")
    ffile(case / "constant/transportProperties", "dictionary", "transportProperties",
          f"transportModel Newtonian;\nnu 1e-6;\nDT {DT};\n")
    ffile(case / "system/controlDict", "dictionary", "controlDict",
          f"application scalarTransportFoam;\nstartFrom latestTime;\nstartTime 0;\nstopAt endTime;\nendTime {int(tf) + max_steps};\n"
          f"deltaT 1;\nwriteControl timeStep;\nwriteInterval {max_steps};\npurgeWrite 0;\nwriteFormat ascii;\n"
          "writePrecision 12;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 8;\nrunTimeModifiable true;\n")
    fvs = (case / "system/fvSolution").read_text()
    fvs = re.sub(r"T \{[^}]*\}", f"T {{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol {inner_rel}; maxIter 2000; }}", fvs)
    fvs = re.sub(r"residualControl \{[^}]*\}", f"residualControl {{ T {res_tol}; }}", fvs)
    (case / "system/fvSolution").write_text(fvs)
    fvs_flow = fvs
    # scalarTransportFoam must not apply the momentum fvOption
    fvo = case / "constant/fvOptions"
    bak = case / "constant/fvOptions.flow"
    if fvo.exists():
        fvo.rename(bak)
    try:
        sh("scalarTransportFoam", case, f"log.scalarTransport.{tag}")
    finally:
        if bak.exists():
            bak.rename(fvo)
    tT = latest_time(case)
    assert tT != tf, "heat solve wrote nothing"
    T = _read_internal(case / tT / "T", False)
    log = (case / f"log.scalarTransport.{tag}").read_text()
    nsteps = len(re.findall(r"\nTime = ", log))
    conv = "solution converged" in log
    shutil.rmtree(case / tT)
    # restore flow residual control for any later flow restarts
    fvs = (case / "system/fvSolution").read_text()
    fvs = re.sub(r"residualControl \{[^}]*\}", "residualControl { U 1e-7; }", fvs)
    (case / "system/fvSolution").write_text(fvs)
    return T, dict(steps=nsteps, converged=conv)

# --------------------------------------------------------------------------------------------- post-processing
def _read_internal(path, vector):
    txt = Path(path).read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*\n?(\d+)\s*\n?\(", txt)
    if not m:
        m2 = re.search(r"internalField\s+uniform\s+([^;]+);", txt)
        raise ValueError(f"uniform field in {path}: {m2.group(1) if m2 else '?'}")
    n = int(m.group(2))
    start = m.end()
    end = txt.index("\n)", start)
    body = txt[start:end]
    if vector:
        arr = np.array(body.replace("(", " ").replace(")", " ").split(), dtype=float).reshape(n, 3)
    else:
        arr = np.array(body.split(), dtype=float)
    return arr

def latest_time(case):
    ts = [d.name for d in Path(case).iterdir() if d.is_dir() and re.fullmatch(r"[0-9.eE+-]+", d.name)]
    ts = sorted(ts, key=float)
    return ts[-1]

def flow_fields(case):
    t = latest_time(case)
    U = _read_internal(Path(case) / t / "U", True)
    V, C = cell_geometry(case)
    assert len(V) == len(U), (len(V), len(U))
    log = (Path(case) / "log.simpleFoam").read_text()
    g = re.findall(r"pressure gradient = ([0-9.eE+-]+)", log)
    res = re.findall(r"Solving for p, Initial residual = ([0-9.eE+-]+)", log)
    return dict(U=U, V=V, C=C, gradp=float(g[-1]), iters=len(re.findall(r"\nTime = ", log)),
                res_p=float(res[-1]) if res else None)

def nondim(ff, T, rho, nu, k, cp, gamma, Vbox, Aw_true, Vf_true):
    """Re, Darcy f, Nu_H1 from fields; geometry quantities from the TRUE (smooth) geometry."""
    U, V, C = ff["U"], ff["V"], ff["C"]
    ux = U[:, 0]
    Qx = np.sum(ux * V)                     # volumetric flow rate * Lx
    uD = Qx / Vbox
    phi = Vf_true / Vbox
    um = uD / phi
    Dh = 4 * Vf_true / Aw_true
    theta = T - gamma * C[:, 0]
    theta_b = np.sum(ux * theta * V) / Qx   # negative: fluid colder than the wall
    q = rho * cp * gamma * Qx / Aw_true     # mean wall heat flux [W/m2]
    h = q / abs(theta_b)
    Re = um * Dh / nu
    f = 2 * ff["gradp"] * Dh / um ** 2      # gradp is kinematic (p/rho)
    return dict(Re=Re, f=f, fRe=f * Re, Nu=h * Dh / k, h=h, um=um, uD=uD, Dh=Dh, phi=phi,
                Vf_mesh_over_true=V.sum() / Vf_true, Ncells=int(V.size), iters=ff["iters"], res_p=ff["res_p"])
