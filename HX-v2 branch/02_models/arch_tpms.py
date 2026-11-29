"""TPMS sheet counterflow cartridge model (HX-v2 candidate).

Core: cylinder D_core x L_core filled with a TPMS sheet lattice of cell size a (one cell axis along the flow).
Hot wastewater: labyrinth A = {F > cA} (porosity phiA), axial in/out through conical end plenums.
Cold water:     labyrinth B = {F < cB} (porosity phiB), side entry/exit through ring manifolds over header
                zones of length L_hdr at each end (heat transfer in header zones conservatively not counted).
Labyrinth f(Re) and Nu(Re,Pr) come from the periodic unit-cell CFD (tpms_corr.json, fitted by fit_tpms.py);
B is the inversion image of {F > -cB}, so it uses the same fits at its own porosity.
"""
import json
import numpy as np
from pathlib import Path
from hxlib import props, K_316L, RHO_316L, DUTY
import tpms

ROOT = Path(__file__).parent
_CORR = None

def corr():
    global _CORR
    if _CORR is None:
        _CORR = json.loads((ROOT / "cfd/tpms_corr.json").read_text())
    return _CORR

def _interp_phi(kind, phi, key):
    """linear interpolation of fit coefficients in porosity."""
    tab = corr()[kind]
    ps = np.array(sorted(float(p) for p in tab))
    phi_c = float(np.clip(phi, ps[0], ps[-1]))
    i = int(np.clip(np.searchsorted(ps, phi_c) - 1, 0, len(ps) - 2))
    w = (phi_c - ps[i]) / (ps[i + 1] - ps[i])
    a = np.array(tab[f"{ps[i]:.2f}"][key]); b = np.array(tab[f"{ps[i + 1]:.2f}"][key])
    return (1 - w) * a + w * b

NU_FACTOR = 1.0      # sensitivity multipliers (1 = CFD-based design values)
F_FACTOR = 1.0

def f_tpms(kind, Re, phi):
    """Darcy friction factor (based on Dh and interstitial velocity)."""
    import final_corr
    if kind in final_corr._load():
        return F_FACTOR * final_corr.f_tpms(kind, Re, phi)
    C1, C2, m = _interp_phi(kind, phi, "f")          # steady fits only (Re <= 60)
    return F_FACTOR * (C1 / Re + C2 * Re ** m)

def nu_tpms(kind, Re, Pr, phi):
    """Nu_H1 based on Dh."""
    import final_corr
    if kind in final_corr._load():
        return NU_FACTOR * final_corr.nu_tpms(kind, Re, Pr, phi)
    Nu0, C, m, n = _interp_phi(kind, phi, "Nu")
    return NU_FACTOR * (Nu0 + C * Re ** m * Pr ** n)

_TAB = {}
def _tables(kind):
    """1-D tables c(phi), S(c) and 2-D t_min(phiA, phiB) (all per unit cell size a)."""
    if kind not in _TAB:
        import json as _j
        from scipy.interpolate import RegularGridInterpolator
        p = ROOT / f"cfd/geom_tables_{kind}.json"
        if p.exists():
            T = _j.loads(p.read_text())
        else:
            phis = np.round(np.arange(0.20, 0.551, 0.01), 3)
            cs = [tpms.c_for_porosity(kind, float(ph)) for ph in phis]
            cgrid = np.linspace(-1.0, 1.0, 41)
            S = [tpms.area_density(kind, float(c), n=96) for c in cgrid]
            T = dict(phis=phis.tolist(), cs=cs, cgrid=cgrid.tolist(), S=S)
            p.write_text(_j.dumps(T))
        tab = _j.loads((ROOT / f"cfd/sheet_table_{kind}.json").read_text())
        pa = sorted({r["phiA_t"] for r in tab}); pb = sorted({r["phiB_t"] for r in tab})
        grid = np.full((len(pa), len(pb)), np.nan)
        for r in tab:
            grid[pa.index(r["phiA_t"]), pb.index(r["phiB_t"])] = r["t_min"]
        T["tmin"] = RegularGridInterpolator((pa, pb), grid, bounds_error=False, fill_value=None)
        thr = _j.loads((ROOT / "cfd/throat_table.json").read_text())[kind]
        T["thr_phi"] = np.array(sorted(float(k) for k in thr)); T["thr"] = np.array([thr[f"{v:.2f}"] for v in T["thr_phi"]])
        _TAB[kind] = T
    return _TAB[kind]

def sheet(kind, phiA, phiB):
    T = _tables(kind)
    cA = float(np.interp(phiA, T["phis"], T["cs"]))
    cBn = float(np.interp(phiB, T["phis"], T["cs"]))
    S = lambda c: float(np.interp(c, T["cgrid"], T["S"]))
    SA, SB, Smid = S(cA), S(cBn), S(0.5 * (cA - cBn))
    phiW = 1 - phiA - phiB
    tmin = float(T["tmin"]([[phiA, phiB]])[0])
    thrA = float(np.interp(phiA, T["thr_phi"], T["thr"])); thrB = float(np.interp(phiB, T["thr_phi"], T["thr"]))
    return dict(cA=cA, cB=-cBn, SA=SA, SB=SB, Smid=Smid, phiW=phiW, t_eff=phiW / Smid, t_min=tmin,
                throatA=thrA, throatB=thrB)

def tpms_cartridge(kind, a, phiA, phiB, D_core, L_core, L_hdr=None, kw=K_316L, t_shell=1.5e-3, d_port=15e-3,
                   ring=8e-3, plenum=None, K_hot=1.5, K_cold=2.0, hdr_factor=0.5):
    g = sheet(kind, phiA, phiB)
    Afr = np.pi * D_core ** 2 / 4
    SvA, SvB, Svm = g["SA"] / a, g["SB"] / a, g["Smid"] / a
    DhA, DhB = 4 * phiA / SvA, 4 * phiB / SvB
    t_eff, t_min = g["t_eff"] * a, g["t_min"] * a
    if L_hdr is None:
        L_hdr = 0.5 * D_core / 2
    if plenum is None:
        plenum = 0.6 * D_core / 2

    def side(phi, Sv, Dh):
        def s(T, m):
            rho, cp, k, mu, Pr = props(T)
            u = m / (rho * phi * Afr)
            Re = rho * u * Dh / mu
            f, Nu = f_tpms(kind, Re, phi), nu_tpms(kind, Re, Pr, phi)
            h = Nu * k / Dh
            return dict(hP=h * Sv * Afr, dpdx=f / Dh * rho * u ** 2 / 2, Re=Re, h=h, u=u, Nu=Nu)
        return s

    hot, cold = side(phiA, SvA, DhA), side(phiB, SvB, DhB)
    Rw = t_eff / (kw * Svm * Afr)
    Aport = np.pi * d_port ** 2 / 4

    def dp_minor(r):
        # ports/plenums + header zones. Hot: axial plenums, the core header zones are part of its path.
        # Cold: ring manifold + radial-inflow header ~ hdr_factor * (core pressure gradient at ~u_core) * R
        rh, rc = props(DUTY["Thi"])[0], props(DUTY["Tci"])[0]
        uh, uc = DUTY["Vh"] / 6e4 / Aport, DUTY["Vc"] / 6e4 / Aport
        hm, cm = r["hot_mid"], r["cold_mid"]
        dph = K_hot * rh * uh ** 2 / 2 + hm["dpdx"] * 2 * L_hdr          # hot also crosses both header zones
        dpc = K_cold * rc * uc ** 2 / 2 + 2 * hdr_factor * cm["dpdx"] * (D_core / 2) * max(1.0, D_core / (4 * L_hdr))
        return dph, dpc

    L_tot = L_core + 2 * L_hdr + 2 * plenum
    D_out = D_core + 2 * t_shell + 2 * ring
    env = np.pi * D_out ** 2 / 4 * L_tot
    V_core = Afr * (L_core + 2 * L_hdr)
    V_metal = g["phiW"] * V_core + np.pi * D_out * t_shell * L_tot + 2 * np.pi * (D_out / 2) ** 2 * t_shell
    geo = dict(A=Svm * Afr * L_core, SvA=SvA, SvB=SvB, DhA=DhA, DhB=DhB, t_eff=t_eff, t_min=t_min,
               phiW=g["phiW"], V_core=V_core, envelope=env, L_total=L_tot, D_outer=D_out, V_metal=V_metal,
               mass=V_metal * RHO_316L, min_passage_hot=g["throatA"] * a, min_passage_cold=g["throatB"] * a,
               L_hdr=L_hdr, cA=g["cA"], cB=g["cB"])
    return dict(hot=hot, cold=cold, Rw=Rw, P_h=SvA * Afr, P_c=SvB * Afr, dp_minor=dp_minor, geo=geo)
