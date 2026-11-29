"""HX-v2 final pipeline: correlations -> sweeps/Pareto -> selection -> full evaluation -> header model ->
sensitivity -> figures -> results/final_results.json (feeds make_report.py)."""
import json, copy
import numpy as np
from pathlib import Path
import hxlib, arch, arch_tpms as at, optimize as opt, final_corr, select_design as sd, evaluate as ev
import header_model as hm, figures
from hxlib import props, DUTY

ROOT = Path(__file__).parent
RES = ROOT / "results"
BUDGET = 10e3
ENV_CAP = 0.5 * 5.14e-3          # half the D3-coil envelope
LAT = dict(kind="gyroid", a=5.5e-3, phiA=0.40, phiB=0.25)

def cartridge(D, L, kw=None, **kw2):
    args = dict(kw=kw) if kw else {}
    args.update(kw2)
    return at.tpms_cartridge(LAT["kind"], LAT["a"], LAT["phiA"], LAT["phiB"], D, L, **args)

def scal(d):
    return {k: (float(v) if isinstance(v, (int, float, np.floating)) else v) for k, v in d.items()}

def main():
    final_corr.build("expected")
    final_corr.build("design")
    final_corr.set_variant("design")
    at._TAB.clear()
    sweeps, fronts, curves = sd.main(BUDGET, rebuild=False, tag="design")
    # ------------------------------------------------------------------ selection
    best = sd.refine(LAT, budget=BUDGET, V_cap=ENV_CAP, H_cap=None)
    _, D, L, eff, env = best
    D = round(D / 2.5e-3) * 2.5e-3
    L = round(L / 10e-3) * 10e-3
    d = cartridge(D, L)
    hx = ev.summary("HX-v2 gyroid cartridge", d, L, dict(D_core=D, L_core=L, **LAT))
    # same duty as D3 (Th_out = 40 C): shortest core at the same diameter
    mk = lambda Lx: dict(hot=cartridge(D, Lx)["hot"], cold=cartridge(D, Lx)["cold"], Rw=cartridge(D, Lx)["Rw"])
    L_d3 = hxlib.length_for(40.0, mk, Lmin=0.02, Lmax=L)
    L_d3 = float(np.ceil(L_d3 / 5e-3) * 5e-3)
    hx_d3duty = ev.summary("HX-v2 at the D3 duty", cartridge(D, L_d3), L_d3, dict(D_core=D, L_core=L_d3, **LAT))
    # standard LPBF build height: overall height over the port spigots <= ~315 mm (L_total <= 285 mm)
    bs = sd.refine(LAT, budget=BUDGET, V_cap=ENV_CAP, H_cap=0.285)
    _, Ds, Ls, _, _ = bs
    hx_std = ev.summary("HX-v2, standard build height", cartridge(Ds, Ls), Ls, dict(D_core=Ds, L_core=Ls, **LAT))
    # expected (frozen-snapshot Nu) performance of the same hardware
    final_corr.set_variant("expected")
    hx_exp = ev.summary("HX-v2 (expected Nu)", cartridge(D, L), L)
    final_corr.set_variant("design")
    # ------------------------------------------------------------------ baselines
    d3 = arch.double_pipe(4.46, Ldev=0.829, envelope=0.94 * 0.28 * 0.024)
    hair = ev.summary("D3 hairpin (as built)", d3, 4.46)
    coil = {}
    for ann in ("low", "high"):
        dc = arch.double_pipe(4.46, coil_D=0.150, annulus=ann, envelope=np.pi / 4 * 0.18 ** 2 * 0.202)
        coil[ann] = ev.summary(f"D3 coil ({ann} annulus bound)", dc, 4.46)
    # best chevron PHE inside the same envelope as HX-v2
    phe_rows = [x for x in sweeps["phe"] if sd.phe_ok(x) and x["dp_h"] <= BUDGET and x["dp_c"] <= BUDGET
                and x["envelope"] <= hx["geo"]["envelope"]]
    pb = max(phe_rows, key=lambda x: x["eff"])
    p = pb["params"]
    dp_ = arch.chevron_phe(p["n"], p["W"], p["Lp"], b=p["b"], pitch=3.5 * p["b"], chevron=p["chevron"])
    phe = ev.summary("best chevron PHE, same envelope", dp_, p["Lp"], dict(params=p))
    # ------------------------------------------------------------------ header model (cold ring header)
    R = D / 2
    g = d["geo"]
    rho_c, cp_c, k_c, mu_c, Pr_c = props(DUTY["Tci"] + 2)
    hres = hm.solve_header(R=R, Lh=g["L_hdr"], Q=DUTY["Vc"] / 6e4, phi=LAT["phiB"], Dh=g["DhB"], rho=rho_c, mu=mu_c,
                           f_of_Re=np.vectorize(lambda Re: at.f_tpms("gyroid", float(Re), LAT["phiB"])), nr=40)
    figures.fig_header(hres, R, g["L_hdr"])
    header = dict(dp_header=hres["dp_header"], profiles=hres["profiles"], grad_core=hres["grad_core"])
    # ------------------------------------------------------------------ axial conduction parameter
    mh, mc = hxlib.mass_flows()
    Cmin = mc * props(DUTY["Tci"])[1]
    Aw_ax = g["phiW"] * np.pi * D ** 2 / 4
    lam = hxlib.K_316L * Aw_ax / (L * Cmin)
    # ------------------------------------------------------------------ sensitivity
    sens = {}
    for name, nf, ff in (("Nu x0.8", 0.8, 1.0), ("Nu x1.2", 1.2, 1.0), ("f x0.7", 1.0, 0.7), ("f x1.5", 1.0, 1.5)):
        at.NU_FACTOR, at.F_FACTOR = nf, ff
        r = ev.rate(cartridge(D, L), L)
        sens[name] = dict(eff=r["eff"], Q=r["Q"], dp_h=r["dp_h"], dp_c=r["dp_c"])
    at.NU_FACTOR, at.F_FACTOR = 1.0, 1.0
    for name, dv in (("hot flow 3 L/min", dict(Vh=3.0)), ("hot flow 5 L/min", dict(Vh=5.0)),
                     ("cold flow 2 L/min", dict(Vc=2.0)), ("cold flow 4 L/min", dict(Vc=4.0)),
                     ("hot inlet 40 C", dict(Thi=40.0)), ("hot inlet 80 C", dict(Thi=80.0))):
        du = dict(DUTY); du.update(dv)
        r = ev.rate(cartridge(D, L), L, duty=du)
        sens[name] = dict(eff=r["eff"], Q=r["Q"], Th_out=r["Th_out"], Tc_out=r["Tc_out"], dp_h=r["dp_h"], dp_c=r["dp_c"])
    rf = ev.rate(cartridge(D, L), L, fouled=True)
    sens["fouled (R''f 0.0004 + 0.0001)"] = dict(eff=rf["eff"], Q=rf["Q"])
    # polymer (PETG) printed versions
    poly = {}
    for nm, Lp_, kwp in (("display size, L_core 120 mm", 120e-3, 0.20), (f"full length {L * 1e3:.0f} mm", L, 0.20)):
        r = ev.rate(cartridge(D, Lp_, kw=kwp), Lp_)
        poly[nm] = dict(eff=r["eff"], Q=r["Q"], UA=r["UA"])
    # ------------------------------------------------------------------ resistance breakdown (per metre, at mid-length)
    items = []
    for label, dd, L_ in (("D3 hairpin (4.46 m)", d3, 4.46),
                          ("D3 coil, optimistic (4.46 m)", arch.double_pipe(4.46, coil_D=0.15, annulus="high"), 4.46),
                          (f"HX-v2 gyroid ({L * 1e3:.0f} mm core)", d, L)):
        r = hxlib.rate_fast(L_, dd["hot"], dd["cold"], dd["Rw"])
        # whole-exchanger resistances [K/W]: per-metre values divided by the length
        items.append((label, 1 / (r["hot_mid"]["hP"] * L_), dd["Rw"] / L_, 1 / (r["cold_mid"]["hP"] * L_)))
    figures.fig_resistances(items)
    # ------------------------------------------------------------------ figures
    pts = [("D3 hairpin (4.46 m, built)", hair["geo"]["envelope"] * 1e3, hair["clean"]["eff"], "s", "#7f7f7f"),
           ("D3 coil (low bound)", coil["low"]["geo"]["envelope"] * 1e3, coil["low"]["clean"]["eff"], "v", "#b07a2a"),
           ("D3 coil (high bound)", coil["high"]["geo"]["envelope"] * 1e3, coil["high"]["clean"]["eff"], "^", "#b07a2a"),
           ("HX-v2 (selected)", hx["geo"]["envelope"] * 1e3, hx["clean"]["eff"], "*", "#c0392b")]
    figures.fig_pareto(curves, pts, BUDGET / 1e3)
    xs = lambda s: np.array(s["clean"]["x"]) / s["clean"]["x"][-1]
    figures.fig_profiles([("HX-v2", xs(hx), hx["clean"]["Th"], hx["clean"]["Tc"], "-"),
                          ("D3 hairpin", xs(hair), hair["clean"]["Th"], hair["clean"]["Tc"], "--"),
                          ("D3 coil (high)", xs(coil["high"]), coil["high"]["clean"]["Th"], coil["high"]["clean"]["Tc"], ":")])
    figures.fig_tpms(lambda key, Re, Pr: at.f_tpms("gyroid", Re, 0.40) if key == "f" else at.nu_tpms("gyroid", Re, Pr, 0.40))
    figures.fig_validation()
    # ------------------------------------------------------------------ save
    fr = {k: [dict(env_L=b["envelope"] * 1e3, eff=b["eff"], params=b["params"], dp_h=b["dp_h"], dp_c=b["dp_c"])
              for b in v] for k, v in fronts.items()}
    corr = json.loads((ROOT / "cfd/tpms_corr_final.json").read_text())
    corr_exp = json.loads((ROOT / "cfd/tpms_corr_expected.json").read_text())
    out = dict(selection=dict(D=D, L=L, env_cap=ENV_CAP, budget=BUDGET, Re_max=sd.RE_MAX, lattice=LAT),
               hx=hx, hx_expected=hx_exp, hx_d3duty=hx_d3duty, hx_std=hx_std, hairpin=hair, coil=coil, phe=phe,
               header=header, lambda_axial=lam, sensitivity=sens, polymer=poly, fronts=fr,
               corr=dict(design={k: {a: b for a, b in v.items() if a != "steady"} for k, v in corr.items()},
                         expected={k: {a: b for a, b in v.items() if a != "steady"} for k, v in corr_exp.items()}))
    def clean(o):
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items() if k not in ("x", "Th", "Tc")}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (np.floating, np.integer)):
            return float(o)
        return o
    (RES / "final_results.json").write_text(json.dumps(clean(out), indent=1, default=float))
    # full profiles separately
    prof = {k: dict(x=v["clean"]["x"], Th=v["clean"]["Th"], Tc=v["clean"]["Tc"])
            for k, v in (("hx", hx), ("hairpin", hair), ("coil_high", coil["high"]), ("coil_low", coil["low"]))}
    (RES / "final_profiles.json").write_text(json.dumps(prof))
    return out

if __name__ == "__main__":
    o = main()
    s = o["selection"]
    print("HX-v2: D %.1f mm L %.0f mm" % (s["D"] * 1e3, s["L"] * 1e3))
    for k in ("hx", "hx_expected", "hx_d3duty", "hx_std", "hairpin", "phe"):
        c = o[k]["clean"]
        print(f"{k:12s} eff {c['eff']:.3f} Q {c['Q']:.0f} Th_out {c['Th_out']:.2f} Tc_out {c['Tc_out']:.2f} dp {c['dp_h']:.0f}/{c['dp_c']:.0f} Pa "
              f"W {c['W_pump']:.3f} | fouled eff {o[k]['fouled']['eff']:.3f}")
    for k in ("low", "high"):
        c = o["coil"][k]["clean"]
        print(f"coil {k:6s} eff {c['eff']:.3f} Q {c['Q']:.0f} dp {c['dp_h']:.0f}/{c['dp_c']:.0f} W {c['W_pump']:.3f}")
    print("header", o["header"]["dp_header"], o["header"]["profiles"])
    print("lambda", o["lambda_axial"])
    print(json.dumps(o["sensitivity"], indent=0))
    print(json.dumps(o["polymer"], indent=0))
