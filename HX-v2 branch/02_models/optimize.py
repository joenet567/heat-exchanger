"""Design sweeps for every architecture under common rules -> Pareto data (effectiveness vs envelope volume)
at pressure-drop budgets. Fast eps-NTU rating (hxlib.rate_fast); optima re-checked with the marching solver.

Common rules (DESIGN RULES, also written into the report):
  duty: hot 4 L/min @ 60 C wastewater, cold 3 L/min @ 20 C, counter flow (D3 basis)
  wastewater-side minimum passage >= 2.0 mm, clean-side >= 1.0 mm (D3 annulus was 1 mm)
  316L walls: tubes 1 mm (D3), plates 0.4 mm, printed TPMS sheet t_min >= 0.5 mm (LPBF)
  pressure drop (core + ports/headers) <= budget on EACH stream
"""
import itertools, json, sys
import numpy as np
from pathlib import Path
import hxlib, arch

OUT = Path(__file__).parent / "results"
OUT.mkdir(exist_ok=True)
BUDGETS = [2e3, 10e3, 30e3, 80e3]

def rec(name, params, r, geo, envelope):
    return dict(arch=name, params=params, eff=r["eff"], Q=r["Q"], Th_out=r["Th_out"], Tc_out=r["Tc_out"],
                dp_h=r["dp_h"], dp_c=r["dp_c"], W_pump=r["W_pump"], UA=r["UA"], NTU=r["NTU"], envelope=envelope,
                mass=geo.get("mass"), A=geo.get("A", geo.get("A_o")), Re_h=r["hot_mid"]["Re"],
                Re_c=r["cold_mid"]["Re"], h_h=r["hot_mid"]["h"], h_c=r["cold_mid"]["h"])

def sweep_phe(flat=False):
    rows = []
    bs = [2.0e-3, 2.5e-3, 3.0e-3]
    chev = [0.0] if flat else [30.0, 45.0, 60.0, 65.0]
    Ws = [0.05, 0.075, 0.10, 0.125, 0.15, 0.20]
    Lps = [0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50]
    ns = [2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40]
    for b, ch, W, Lp, n in itertools.product(bs, chev, Ws, Lps, ns):
        if flat:
            d = arch.flat_plates(n, W, Lp, b=b)
        else:
            d = arch.chevron_phe(n, W, Lp, b=b, pitch=3.5 * b, chevron=ch)
        try:
            r = hxlib.rate_fast(Lp, d["hot"], d["cold"], d["Rw"], dp_minor=d["dp_minor"])
        except Exception:
            continue
        p = dict(b=b, chevron=ch, W=W, Lp=Lp, n=n)
        x = rec("flat plates" if flat else "chevron PHE", p, r, d["geo"], d["geo"]["envelope"])
        x["Re_min"] = min(x["Re_h"], x["Re_c"])
        rows.append(x)
    return rows

def coil_envelope(L, Dc, Dsh_out, n_par):
    pitch = Dsh_out + 6e-3
    turns = L / (np.pi * Dc)
    H = turns * pitch * n_par + 0.03         # parallel coils stacked, + headers
    W = Dc + Dsh_out + 0.014
    return np.pi / 4 * W ** 2 * H

def hairpin_envelope(L, Lleg, Dsh_out, n_par):
    legs = np.ceil(L / Lleg) * n_par
    return (Lleg + 0.11) * legs * (Dsh_out + 0.040) * (Dsh_out + 0.008)

def sweep_double_pipe(coil):
    rows = []
    gaps = [0.5e-3, 0.75e-3, 1.0e-3, 1.5e-3, 2.0e-3, 3.0e-3, 4.0e-3]
    Dis = [0.006, 0.008, 0.010, 0.014]
    Ls = [1, 2, 3, 4.46, 6, 8, 10, 14, 20]
    npar = [1, 2, 3, 4]
    Dcs = [0.10, 0.15, 0.25] if coil else [None]
    for gap, Di, L, n, Dc in itertools.product(gaps, Dis, Ls, npar, Dcs):
        Do = Di + 2e-3
        if coil and Dc < 8 * (Do + 2 * gap):
            continue
        d = arch.double_pipe(L, Di=Di, Do=Do, gap=gap, Ldev=0.829 if not coil else 1.0, coil_D=Dc,
                             annulus="high", n_par=n)
        try:
            r = hxlib.rate_fast(L, d["hot"], d["cold"], d["Rw"], dp_minor=d["dp_minor"])
        except Exception:
            continue
        Dsh_out = Do + 2 * gap + 2e-3
        env = coil_envelope(L, Dc, Dsh_out, n) if coil else hairpin_envelope(L, 0.829, Dsh_out, n)
        p = dict(gap=gap, Di=Di, L=L, n_par=n, Dc=Dc)
        rows.append(rec("helical coil (optimistic annulus)" if coil else "hairpin double pipe", p, r, d["geo"], env))
    return rows

def pareto(rows, budget, env_bins):
    ok = [x for x in rows if x["dp_h"] <= budget and x["dp_c"] <= budget]
    out = []
    for vmax in env_bins:
        c = [x for x in ok if x["envelope"] <= vmax]
        if c:
            out.append(max(c, key=lambda x: x["eff"]))
        else:
            out.append(None)
    return out

def sweep_tpms(kind, Re_max=None, t_min_req=0.5e-3, thr_hot=2.0e-3, thr_cold=1.0e-3):
    import arch_tpms as at
    rows = []
    a_s = [3.5e-3, 4e-3, 4.5e-3, 5e-3, 5.5e-3, 6e-3, 7e-3, 8e-3, 10e-3]
    phis = np.round(np.arange(0.25, 0.4501, 0.025), 3)
    Ds = [30e-3, 40e-3, 50e-3, 60e-3, 70e-3, 80e-3, 90e-3, 100e-3, 110e-3, 120e-3]
    Ls = [30e-3, 40e-3, 60e-3, 80e-3, 100e-3, 130e-3, 160e-3, 200e-3, 250e-3, 300e-3]
    for a, pA, pB in itertools.product(a_s, phis, phis):
        g = at.sheet(kind, pA, pB)
        if g["t_min"] * a < t_min_req or g["throatA"] * a < thr_hot or g["throatB"] * a < thr_cold:
            continue
        for D, L in itertools.product(Ds, Ls):
            d = at.tpms_cartridge(kind, a, pA, pB, D, L)
            try:
                r = hxlib.rate_fast(L, d["hot"], d["cold"], d["Rw"], dp_minor=d["dp_minor"])
            except Exception:
                continue
            p = dict(kind=kind, a=a, phiA=float(pA), phiB=float(pB), D=D, L=L)
            x = rec(f"TPMS {kind}", p, r, d["geo"], d["geo"]["envelope"])
            x.update(t_min=g["t_min"] * a, throat_h=g["throatA"] * a, throat_c=g["throatB"] * a,
                     Re_max=max(x["Re_h"], x["Re_c"]))
            rows.append(x)
    return rows

if __name__ == "__main__":
    which = sys.argv[1:] or ["phe", "flat", "hairpin", "coil"]
    for w in which:
        if w == "phe":
            rows = sweep_phe()
        elif w == "flat":
            rows = sweep_phe(flat=True)
        elif w == "hairpin":
            rows = sweep_double_pipe(False)
        elif w == "coil":
            rows = sweep_double_pipe(True)
        elif w.startswith("tpms_"):
            rows = sweep_tpms(w.split("_", 1)[1])
        (OUT / f"sweep_{w}.json").write_text(json.dumps(rows, default=float))
        print(w, len(rows), "designs", flush=True)
