"""Fit TPMS labyrinth correlations from the periodic unit-cell CFD (steady laminar regime).
  f  = C1/Re + C2*Re^m               (Darcy, Dh and interstitial velocity)
  Nu = Nu0 + C*Re^m*Pr^n             (H1, periodic fully developed)
Writes cfd/tpms_corr.json and a figure; prints fit quality."""
import json, glob
import numpy as np
from pathlib import Path
from scipy.optimize import least_squares

ROOT = Path(__file__).parent

def load(N=64):
    data = {}
    for f in glob.glob(str(ROOT / f"cfd/tpms/*_N{N}.json")):
        rows = json.loads(Path(f).read_text())
        for r in rows:
            if not r.get("heat_converged", True):
                continue
            data.setdefault(r["kind"], {}).setdefault(f"{r['phi_target']:.2f}", []).append(r)
    return data

def fit_f(Re, f):
    def res(p):
        C1, C2, m = p
        return np.log(C1 / Re + C2 * Re ** m) - np.log(f)
    s = least_squares(res, [150.0, 1.0, 0.0], bounds=([1, 1e-4, -1.0], [2000, 100, 1.0]))
    return s.x, float(np.max(np.abs(np.expm1(s.fun))))

def fit_nu(Re, Pr, Nu):
    def res(p):
        Nu0, C, m, n = p
        return np.log(Nu0 + C * Re ** m * Pr ** n) - np.log(Nu)
    s = least_squares(res, [3.0, 0.5, 0.6, 0.35], bounds=([0.0, 1e-4, 0.1, 0.0], [20, 50, 1.5, 1.0]))
    return s.x, float(np.max(np.abs(np.expm1(s.fun))))

def main():
    data = load()
    out, report = {}, []
    for kind, byphi in data.items():
        for phi, rows in sorted(byphi.items()):
            # unique flow points for f
            fl = {}
            for r in rows:
                fl[round(r["Re_target"], 3)] = (r["Re"], r["f"])
            Re_f = np.array([v[0] for v in fl.values()]); f_v = np.array([v[1] for v in fl.values()])
            Re_n = np.array([r["Re"] for r in rows]); Pr_n = np.array([r["Pr"] for r in rows])
            Nu_v = np.array([r["Nu"] for r in rows])
            if len(Re_f) < 3 or len(Nu_v) < 5:
                report.append(f"{kind} phi={phi}: not enough points ({len(Re_f)} flow, {len(Nu_v)} heat)")
                continue
            pf, ef = fit_f(Re_f, f_v)
            pn, en = fit_nu(Re_n, Pr_n, Nu_v)
            out.setdefault(kind, {})[phi] = dict(f=list(pf), Nu=list(pn), Re_range=[float(Re_f.min()), float(Re_f.max())],
                                                 Pr_range=[float(Pr_n.min()), float(Pr_n.max())], max_err_f=ef, max_err_Nu=en,
                                                 n_flow=len(Re_f), n_heat=len(Nu_v))
            report.append(f"{kind} phi={phi}: f = {pf[0]:.1f}/Re + {pf[1]:.3f} Re^{pf[2]:.3f} (max err {100*ef:.1f}%), "
                          f"Nu = {pn[0]:.2f} + {pn[1]:.3f} Re^{pn[2]:.3f} Pr^{pn[3]:.3f} (max err {100*en:.1f}%), "
                          f"Re {Re_f.min():.0f}-{Re_f.max():.0f}")
    (ROOT / "cfd/tpms_corr.json").write_text(json.dumps(out, indent=1))
    print("\n".join(report))
    return out, data

if __name__ == "__main__":
    main()
