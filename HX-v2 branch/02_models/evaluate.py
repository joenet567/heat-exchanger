"""Full evaluation of a design: 1-D marching rating (local properties), clean and fouled, off-design,
correlation-uncertainty band, second-law numbers. Used for HX-v2 and for the D3 hairpin / D3 coil baselines."""
import numpy as np
import hxlib
from hxlib import props, DUTY

RF_WASTE, RF_CLEAN = 0.0004, 0.0001       # m2K/W, as the main workbook's D4 case

def entropy_gen(r, duty=DUTY):
    """Entropy generation rate [W/K]: heat transfer across finite dT + fluid friction (Bejan)."""
    mh, mc = hxlib.mass_flows(duty)
    Thi, Tci = duty["Thi"] + 273.15, duty["Tci"] + 273.15
    Tho, Tco = r["Th_out"] + 273.15, r["Tc_out"] + 273.15
    cph, cpc = props(0.5 * (duty["Thi"] + r["Th_out"]))[1], props(0.5 * (duty["Tci"] + r["Tc_out"]))[1]
    S_dT = mh * cph * np.log(Tho / Thi) + mc * cpc * np.log(Tco / Tci)
    rho_h, rho_c = props(duty["Thi"])[0], props(duty["Tci"])[0]
    S_dp = mh * r["dp_h"] / (rho_h * 0.5 * (Thi + Tho)) + mc * r["dp_c"] / (rho_c * 0.5 * (Tci + Tco))
    return S_dT, S_dp

def rate(d, L, duty=DUTY, fouled=False, N=120):
    kw = {}
    if fouled:
        kw = dict(Rf_h=RF_WASTE, Rf_c=RF_CLEAN, P_h=d["P_h"], P_c=d["P_c"])
    r = hxlib.solve_counterflow(L, d["hot"], d["cold"], d["Rw"], duty=duty, N=N, dp_minor=d["dp_minor"], **kw)
    S_dT, S_dp = entropy_gen(r, duty)
    r.update(S_gen_dT=S_dT, S_gen_dp=S_dp, Be=S_dT / (S_dT + S_dp))
    return r

def summary(name, d, L, extra=None):
    out = dict(name=name)
    for tag, fouled in (("clean", False), ("fouled", True)):
        r = rate(d, L, fouled=fouled)
        out[tag] = dict(eff=r["eff"], Q=r["Q"], Th_out=r["Th_out"], Tc_out=r["Tc_out"], dp_h=r["dp_h"], dp_c=r["dp_c"],
                        W_pump=r["W_pump"], UA=r["UA"], NTU=r["NTU"], Re_h=r["hot_mid"]["Re"], Re_c=r["cold_mid"]["Re"],
                        h_h=r["hot_mid"]["h"], h_c=r["cold_mid"]["h"], S_gen_dT=r["S_gen_dT"], S_gen_dp=r["S_gen_dp"],
                        x=r["x"].tolist(), Th=r["Th"].tolist(), Tc=r["Tc"].tolist())
    out["geo"] = {k: (float(v) if isinstance(v, (int, float, np.floating)) else v) for k, v in d["geo"].items()}
    if extra:
        out.update(extra)
    return out
