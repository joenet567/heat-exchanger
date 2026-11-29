"""Design correlations for TPMS labyrinths (gyroid, diamond) over Re 10-600, Pr 3-7.
  * steady laminar unit-cell CFD (Re <= 60), several porosities (64^3)
  * transient (unsteady laminar) unit-cell CFD at phi = 0.40 above the onset (Re 100-600, 48^3 and 64^3):
    time-mean friction factor; heat transfer on the TIME-MEAN flow (conservative: omits unsteady mixing)
Composite forms fitted to the phi = 0.40 data of each kind:
    f = C1/Re + C2*Re^m ;   Nu = (Nu0^3 + (C*Re^m*Pr^n)^3)^(1/3)
Porosity dependence: ratio of the steady fit at phi to the steady fit at 0.40 (evaluated at min(Re, 60)).
"""
import json, glob
import numpy as np
from pathlib import Path
from scipy.optimize import least_squares
import fit_tpms

ROOT = Path(__file__).parent

def nu_form(p, Re, Pr):
    Nu0, C, m, n = p
    return (Nu0 ** 3 + (C * Re ** m * Pr ** n) ** 3) ** (1 / 3)

def f_form(p, Re):
    C1, C2, m = p
    return C1 / Re + C2 * Re ** m

def transient_points(kind):
    tr = []
    for f in glob.glob(str(ROOT / f"cfd/tpms/transient_{kind}_phi0.40_N*.json")):
        tr += json.loads(Path(f).read_text())
    if kind == "gyroid":
        t64 = ROOT / "cfd/tpms/test_transient/transient_result.json"
        if t64.exists():
            tr.append(json.loads(t64.read_text()))
    return tr

def build(variant="design"):
    steady, data = fit_tpms.main()
    out = {}
    for kind in ("gyroid", "diamond"):
        if kind not in data or "0.40" not in data[kind]:
            continue
        rows40 = data[kind]["0.40"]
        Re_f = {round(r["Re_target"]): (r["Re"], r["f"]) for r in rows40}
        if len(Re_f) < 3:
            continue
        ReF = [v[0] for v in Re_f.values()]; fF = [v[1] for v in Re_f.values()]
        ReN = [r["Re"] for r in rows40]; PrN = [r["Pr"] for r in rows40]; NuN = [r["Nu"] for r in rows40]
        tr = transient_points(kind)
        for t in tr:
            ReF.append(t["Re"]); fF.append(t["f"])
            src = t["Nu_mean_flow"] if variant == "design" else {k: float(np.mean(v)) for k, v in t["Nu_snapshots"].items()}
            for Pr, Nu in src.items():
                ReN.append(t["Re"]); PrN.append(float(Pr)); NuN.append(Nu)
        ReF, fF = np.array(ReF), np.array(fF)
        ReN, PrN, NuN = np.array(ReN), np.array(PrN), np.array(NuN)
        sf = least_squares(lambda p: np.log(f_form(p, ReF)) - np.log(fF), [150, 1.0, 0.0],
                           bounds=([1, 1e-4, -1], [2000, 100, 1]))
        sn = least_squares(lambda p: np.log(nu_form(p, ReN, PrN)) - np.log(NuN), [6.0, 0.5, 0.6, 0.35],
                           bounds=([1, 1e-4, 0.1, 0.0], [20, 50, 1.5, 1.0]))
        # raw data for monotone interpolation (design mode)
        order = np.argsort(ReF)
        tabF = dict(Re=ReF[order].tolist(), f=fF[order].tolist())
        tabN = {}
        for Pr in sorted(set(PrN.tolist())):
            m = PrN == Pr
            o2 = np.argsort(ReN[m])
            tabN[f"{Pr:g}"] = dict(Re=ReN[m][o2].tolist(), Nu=NuN[m][o2].tolist())
        out[kind] = dict(f40=list(sf.x), Nu40=list(sn.x), Re_range=[float(ReF.min()), float(ReF.max())],
                         table_f=tabF, table_Nu=tabN,
                         max_err_f=float(np.max(np.abs(np.expm1(sf.fun)))),
                         max_err_Nu=float(np.max(np.abs(np.expm1(sn.fun)))),
                         rms_err_Nu=float(np.sqrt(np.mean(np.expm1(sn.fun) ** 2))),
                         steady=steady.get(kind, {}), n_transient=len(tr), Re_transient=[float(t["Re"]) for t in tr],
                         note="Nu above onset from the time-mean flow (conservative); f time-mean.")
    name = "cfd/tpms_corr_final.json" if variant == "design" else "cfd/tpms_corr_expected.json"
    (ROOT / name).write_text(json.dumps(out, indent=1))
    global _C
    _C = None
    return out

_C = None
VARIANT = "design"          # "design" (mean-flow Nu, conservative) or "expected" (frozen-snapshot Nu)
def _load():
    global _C
    if _C is None:
        name = "cfd/tpms_corr_final.json" if VARIANT == "design" else "cfd/tpms_corr_expected.json"
        _C = json.loads((ROOT / name).read_text())
    return _C

def set_variant(v):
    global VARIANT, _C
    VARIANT, _C = v, None
    _PCH.clear()

def _steady_ratio(kind, phi, Re, Pr, key):
    C = _load()[kind]["steady"]
    if len(C) < 2:
        return 1.0
    ps = sorted(float(p) for p in C)
    phi = float(np.clip(phi, ps[0], ps[-1]))
    Re = min(Re, 60.0)
    def val(pkey):
        c = C[pkey]
        if key == "f":
            C1, C2, m = c["f"]; return C1 / Re + C2 * Re ** m
        Nu0, Cc, m, n = c["Nu"]; return Nu0 + Cc * Re ** m * Pr ** n
    i = int(np.clip(np.searchsorted(ps, phi) - 1, 0, len(ps) - 2))
    w = (phi - ps[i]) / (ps[i + 1] - ps[i])
    v = (1 - w) * val(f"{ps[i]:.2f}") + w * val(f"{ps[i + 1]:.2f}")
    return v / val("0.40")

MODE = "table"     # "table": monotone (PCHIP) interpolation through the CFD points; "fit": composite fit

_PCH = {}
def _pchip_loglog(x, y, xq):
    """monotone cubic interpolation in log-log through the CFD points (cached; clamped outside the data)."""
    key = (tuple(np.round(x, 6)), tuple(np.round(y, 6)))
    if key not in _PCH:
        from scipy.interpolate import PchipInterpolator
        lx, ly = np.log(np.asarray(x)), np.log(np.asarray(y))
        ux = np.unique(np.round(lx, 3))
        xx = np.array([lx[np.isclose(np.round(lx, 3), u)].mean() for u in ux])
        yy = np.array([ly[np.isclose(np.round(lx, 3), u)].mean() for u in ux])
        _PCH[key] = (PchipInterpolator(xx, yy), xx[0], xx[-1])
    f, lo, hi = _PCH[key]
    return float(np.exp(f(np.clip(np.log(xq), lo, hi))))

def f_tpms(kind, Re, phi):
    C = _load()[kind]
    if MODE == "table" and "table_f" in C:
        base = _pchip_loglog(C["table_f"]["Re"], C["table_f"]["f"], Re)
    else:
        base = f_form(C["f40"], Re)
    return base * _steady_ratio(kind, phi, Re, 5.0, "f")

def nu_tpms(kind, Re, Pr, phi):
    C = _load()[kind]
    if MODE == "table" and "table_Nu" in C:
        tab = C["table_Nu"]
        Ps = sorted(float(p) for p in tab)
        vals = [_pchip_loglog(tab[f"{p:g}"]["Re"], tab[f"{p:g}"]["Nu"], Re) for p in Ps]
        if len(Ps) == 1:
            base = vals[0]
        else:   # power law in Pr between the two simulated Prandtl numbers (log-log interpolation/extrapolation)
            n = np.log(vals[-1] / vals[0]) / np.log(Ps[-1] / Ps[0])
            base = vals[0] * (Pr / Ps[0]) ** n
    else:
        base = nu_form(C["Nu40"], Re, Pr)
    return base * _steady_ratio(kind, phi, Re, Pr, "Nu")

# backwards-compatible names
def f_gyroid(Re, phi):
    return f_tpms("gyroid", Re, phi)

def nu_gyroid(Re, Pr, phi):
    return nu_tpms("gyroid", Re, Pr, phi)

if __name__ == "__main__":
    build("expected")
    o = build("design")
    for k, v in o.items():
        print(k, json.dumps({a: b for a, b in v.items() if a != "steady"}, indent=1))
