"""Post-process the transient (unsteady laminar) unit-cell run:
 * time-averaged friction factor from the meanVelocityForce gradient history (log)
 * heat transfer on (a) the time-mean flow and (b) frozen snapshots, with the validated steady H1 method.
usage: python3 transient_post.py <case> <phi> <t_start> [kind]
"""
import sys, re, json, shutil
import numpy as np
from pathlib import Path
import voxfoam as vf, tpms

RHO, CP, NU = 995.6, 4180.0, 8.005e-7
A_CELL, GAMMA = 6e-3, 50.0

def main(case, phi, t_start, kind="gyroid", Prs=(3.0, 7.0)):
    case = Path(case)
    log = (case / "log.pimpleFoam").read_text()
    blocks = re.split(r"\nTime = ", log)[1:]
    t, g = [], []
    for b in blocks:
        tt = float(b.split("\n", 1)[0])
        m = re.findall(r"pressure gradient = ([0-9.eE+-]+)", b)
        if m:
            t.append(tt); g.append(float(m[-1]))
    t, g = np.array(t), np.array(g)
    sel = t >= t_start
    # time-weighted average gradient
    tw, gw = t[sel], g[sel]
    gbar = np.trapezoid(gw, tw) / (tw[-1] - tw[0])
    gstd = np.sqrt(np.trapezoid((gw - gbar) ** 2, tw) / (tw[-1] - tw[0]))
    c = tpms.c_for_porosity(kind, phi)
    geo = tpms.labyrinth_geometry(kind, c, A_CELL)
    Dh = geo["Dh"]
    fo = (case / "constant/fvOptions").read_text()
    Ubar = float(re.search(r"Ubar\s+\(([0-9.eE+-]+)", fo).group(1))
    # mean interstitial velocity from snapshots (true geometry), Ubar is mesh-fluid average
    snaps = sorted([d.name for d in case.iterdir() if d.is_dir() and re.fullmatch(r"[0-9.]+", d.name)
                    and float(d.name) >= t_start and (d / "U").exists()], key=float)
    V, C = vf.cell_geometry(case)
    Vbox = A_CELL ** 3
    Us = [vf._read_internal(case / s / "U", True) for s in snaps]
    um = np.mean([np.sum(U[:, 0] * V) / Vbox / geo["phi"] for U in Us])
    Re = um * Dh / NU
    f = 2 * gbar * Dh / um ** 2
    out = dict(case=case.name, kind=kind, phi=phi, Re=Re, f=f, fRe=f * Re, grad_mean=gbar, grad_cov=gstd / gbar,
               t_window=[float(tw[0]), float(tw[-1])], n_snap=len(snaps), Nu_mean_flow={}, Nu_snapshots={})
    # (a) mean flow: average U and phi of the snapshots into a new time directory
    mean_dir = case / "99999"
    if mean_dir.exists():
        shutil.rmtree(mean_dir)
    mean_dir.mkdir()
    Um = np.mean(Us, axis=0)
    txtU = (case / snaps[-1] / "U").read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s*\n?(\d+)\s*\n?\(", txtU)
    end = txtU.index("\n)", m.end())
    body = "\n".join(f"({a:.10g} {b:.10g} {c_:.10g})" for a, b, c_ in Um)
    (mean_dir / "U").write_text(txtU[:m.end()] + "\n" + body + txtU[end:])
    # phi: average the face fluxes (same face ordering in every snapshot)
    # average ALL nonuniform scalar lists in phi (internal field AND every boundary patch) so that the
    # time-mean flux is exactly conservative (incl. the cyclic patches)
    pat = re.compile(r"nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\(")
    def lists(txt):
        out = []
        for mm in pat.finditer(txt):
            e2 = txt.index(")", mm.end())
            out.append((mm.end(), e2, np.array(txt[mm.end():e2].split(), float)))
        return out
    allL = [lists((case / s / "phi").read_text()) for s in snaps]
    txt = (case / snaps[-1] / "phi").read_text()
    pieces, last = [], 0
    for j, (st, en, _) in enumerate(allL[-1]):
        mean_vals = np.mean([L[j][2] for L in allL], axis=0)
        pieces.append(txt[last:st] + "\n" + "\n".join(f"{v:.12g}" for v in mean_vals) + "\n")
        last = en
    pieces.append(txt[last:])
    (mean_dir / "phi").write_text("".join(pieces))
    shutil.copy(case / snaps[-1] / "p", mean_dir / "p")
    # heat solves need a steady-state fvSchemes/fvSolution
    for f_ in ("fvSchemes", "fvSolution"):
        shutil.copy(case / "system" / f_, case / "system" / (f_ + ".transient"))
    sch = (case / "system/fvSchemes").read_text().replace("ddtSchemes { default backward; }", "ddtSchemes { default steadyState; }")
    if "div(phi,T)" not in sch:
        sch = sch.replace("div(phi,U)      Gauss linear;", "div(phi,U)      Gauss linear;\n    div(phi,T)      bounded Gauss linearUpwind grad(T);")
    (case / "system/fvSchemes").write_text(sch)
    (case / "system/fvSolution").write_text("""FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers { T { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0.05; maxIter 2000; } }
SIMPLE { nNonOrthogonalCorrectors 0; residualControl { T 1e-8; } }
""")
    def heat_on(dirname):
        # move other time dirs away temporarily so latest_time = dirname
        for Pr in Prs:
            DT = NU / Pr
            k = DT * RHO * CP
            T, hs = vf.solve_heat(case, DT, GAMMA, A_CELL, tag=f"{dirname}_Pr{Pr:g}", max_steps=8000, res_tol=1e-8)
            Uf = vf._read_internal(case / dirname / "U", True)
            ff = dict(U=Uf, V=V, C=C, gradp=gbar, iters=0, res_p=None)
            r = vf.nondim(ff, T, RHO, NU, k, CP, GAMMA, Vbox, geo["Sv"] * Vbox, geo["phi"] * Vbox)
            yield Pr, r["Nu"], hs["converged"]
    for Pr, Nu, conv in heat_on("99999"):
        out["Nu_mean_flow"][str(Pr)] = Nu
    # frozen snapshots (latest_time picks the max-named dir, so rename each snapshot to 99999 in turn)
    shutil.rmtree(mean_dir)
    for s in snaps[-3:]:
        tmp = case / "99999"
        shutil.copytree(case / s, tmp)
        for Pr, Nu, conv in heat_on("99999"):
            out["Nu_snapshots"].setdefault(str(Pr), []).append(Nu)
        shutil.rmtree(tmp)
    for f_ in ("fvSchemes", "fvSolution"):
        shutil.move(case / "system" / (f_ + ".transient"), case / "system" / f_)
    print(json.dumps(out, indent=1))
    (case / "transient_result.json").write_text(json.dumps(out, indent=1))
    return out

if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4] if len(sys.argv) > 4 else "gyroid")
