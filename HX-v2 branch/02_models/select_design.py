"""Architecture comparison and HX-v2 selection.
1) rebuild gyroid design correlations (steady + transient CFD)
2) sweep the gyroid cartridge; load the hairpin / coil / flat-plate / chevron-PHE sweeps
3) Pareto fronts (effectiveness vs envelope) at pressure-drop budgets; figure
4) HX-v2 = refined optimum: max effectiveness with envelope <= V_cap, dp <= budget, printable height
"""
import json, itertools
import numpy as np
from pathlib import Path
from scipy.optimize import minimize
import hxlib, arch, arch_tpms as at, optimize as opt, final_corr, figures

ROOT = Path(__file__).parent
RES = ROOT / "results"
RE_MAX = 300.0          # upper limit of the transient CFD data (Re 100-300)

def tpms_ok(x):
    return x["Re_h"] <= RE_MAX and x["Re_c"] <= RE_MAX

def phe_ok(x):
    p = x["params"]
    return p["Lp"] / p["W"] <= 5.0 and x["Re_min"] >= 150

def front(rows, budget, bins, ok=lambda x: True):
    good = [x for x in rows if x["dp_h"] <= budget and x["dp_c"] <= budget and ok(x)]
    xs, ys, best = [], [], []
    for vb in bins:
        c = [x for x in good if x["envelope"] <= vb]
        if c:
            b = max(c, key=lambda x: x["eff"])
            if not ys or b["eff"] > ys[-1] + 1e-9:
                xs.append(b["envelope"] * 1e3); ys.append(b["eff"]); best.append(b)
    return xs, ys, best

def main(budget=10e3, rebuild=True, tag="design"):
    if rebuild:
        final_corr.build()
    at._TAB.clear()
    rows_t = opt.sweep_tpms("gyroid")
    (RES / f"sweep_tpms_gyroid_{tag}.json").write_text(json.dumps(rows_t, default=float))
    sweeps = {k: json.loads((RES / f"sweep_{k}.json").read_text()) for k in ("hairpin", "coil", "flat", "phe")}
    sweeps["tpms"] = rows_t
    bins = np.logspace(np.log10(0.15e-3), np.log10(12e-3), 60)
    labels = {"hairpin": "hairpin double pipe (optimised)", "coil": "helical coil double pipe (optimised, optimistic)",
              "flat": "flat-plate minichannels (b $\\geq$ 2 mm)", "phe": "chevron plate HX (Martin/VDI)",
              "tpms": "gyroid TPMS cartridge (this work, CFD)"}
    oks = {"phe": phe_ok, "flat": phe_ok, "tpms": tpms_ok}
    curves, fronts = {}, {}
    for k in ("hairpin", "coil", "flat", "phe", "tpms"):
        xs, ys, best = front(sweeps[k], budget, bins, oks.get(k, lambda x: True))
        curves[labels[k]] = (xs, ys, figures.COL[k])
        fronts[k] = best
    return sweeps, fronts, curves

def refine(x0, budget=10e3, V_cap=None, H_cap=0.25, eff_target=None):
    """Continuous refinement of a gyroid design: variables (D, L) at fixed lattice (a, phiA, phiB)."""
    kind, a, pA, pB = "gyroid", x0["a"], x0["phiA"], x0["phiB"]
    def run(D, L):
        d = at.tpms_cartridge(kind, a, pA, pB, D, L)
        return d, hxlib.rate_fast(L, d["hot"], d["cold"], d["Rw"], dp_minor=d["dp_minor"])
    best = None
    for D in np.arange(30e-3, 121e-3, 2.5e-3):
        for L in np.arange(30e-3, 301e-3, 5e-3):
            d, r = run(D, L)
            g = d["geo"]
            if r["dp_h"] > budget or r["dp_c"] > budget:
                continue
            if max(r["hot_mid"]["Re"], r["cold_mid"]["Re"]) > RE_MAX:
                continue
            if H_cap and g["L_total"] > H_cap:
                continue
            if V_cap and g["envelope"] > V_cap:
                continue
            if eff_target is not None:
                if r["eff"] < eff_target:
                    continue
                score = -g["envelope"]
            else:
                score = r["eff"]
            if best is None or score > best[0]:
                best = (score, D, L, r["eff"], g["envelope"])
    return best

if __name__ == "__main__":
    sweeps, fronts, curves = main()
    out = {k: [dict(env_L=b["envelope"] * 1e3, eff=b["eff"], params=b["params"], dp_h=b["dp_h"], dp_c=b["dp_c"])
               for b in v] for k, v in fronts.items()}
    (RES / "pareto_10kPa.json").write_text(json.dumps(out, indent=1, default=float))
    for k, v in fronts.items():
        print(k, [(round(b["envelope"] * 1e3, 2), round(b["eff"], 3)) for b in v][-12:])
