"""hxlib - thermal-hydraulic models for the HX-v2 branch (41057 Thermofluids A mini-project, group 8).

Every architecture is rated for the same duty (design basis D3: hot wastewater 4 L/min at 60 C,
clean cold water 3 L/min at 20 C, counter flow) with the same 1-D counterflow marching solver and the
same water-property table as the main project's hx_sim.py / HX_Analytical_Model_v4.xlsx.

A 'side' is a callable side(T, m) -> dict(hP=h*wetted area per metre [W/(m K)], dpdx [Pa/m], ...).
The local conductance per metre is
    UA' = 1 / ( 1/hP_h + Rf_h/P_h + R_wall' + Rf_c/P_c + 1/hP_c ).
"""
import numpy as np

# ----------------------------------------------------------------------------------- water properties
# Identical to hx_sim.py (Props sheet of HX_Analytical_Model_v4.xlsx), linear interpolation 5..95 C.
_T = np.arange(5, 100, 5.0)
_rho = np.array([999.97, 999.7, 999.1, 998.21, 997.05, 995.65, 994.03, 992.22, 990.21, 988.04, 985.69, 983.2,
                 980.55, 977.76, 974.84, 971.79, 968.61, 965.31, 961.89])
_cp = np.array([4205, 4195.2, 4188.5, 4184.1, 4181.3, 4179.8, 4179.3, 4179.4, 4180.1, 4181.3, 4183, 4185, 4187.3,
                4190.1, 4193.2, 4196.8, 4200.7, 4205.2, 4210.2])
_k = np.array([.5678, .5788, .5888, .598, .6065, .6144, .6217, .6285, .6348, .6406, .646, .651, .6556, .6598,
               .6636, .667, .6701, .6728, .6752])
_mu = np.array([1.5182e-3, 1.3059e-3, 1.1376e-3, 1.0016e-3, 8.9002e-4, 7.9722e-4, 7.1913e-4, 6.5273e-4,
                5.9577e-4, 5.4652e-4, 5.0362e-4, 4.6604e-4, 4.329e-4, 4.0355e-4, 3.7742e-4, 3.5405e-4,
                3.3308e-4, 3.1418e-4, 2.9709e-4])
_Hc = np.concatenate([[0], np.cumsum((_cp[1:] + _cp[:-1]) / 2 * 5)])

def props(T):
    rho, cp, k, mu = (np.interp(T, _T, p) for p in (_rho, _cp, _k, _mu))
    return rho, cp, k, mu, mu * cp / k

def enthalpy(T):
    T = np.clip(T, 5, 95)
    i = np.minimum(((T - 5) // 5).astype(int) if np.ndim(T) else int((T - 5) // 5), 17)
    d = T - _T[i]
    return _Hc[i] + _cp[i] * d + 0.5 * (_cp[i + 1] - _cp[i]) / 5 * d * d

K_316L = 15.0          # W/(m K), as hx_sim.py
RHO_316L = 7980.0      # kg/m3
DUTY = dict(Vh=4.0, Vc=3.0, Thi=60.0, Tci=20.0)   # L/min, C  (design basis D3)

def mass_flows(duty=DUTY):
    return duty["Vh"] / 6e4 * props(duty["Thi"])[0], duty["Vc"] / 6e4 * props(duty["Tci"])[0]

# ----------------------------------------------------------------------------------- correlations
def gnielinski(Re, Pr):
    f = (0.790 * np.log(Re) - 1.64) ** -2
    return f, (f / 8) * (Re - 1000) * Pr / (1 + 12.7 * np.sqrt(f / 8) * (Pr ** (2 / 3) - 1))

def blend(Re, Pr, nu_lam):
    """VDI / Gnielinski (2013) transition blend 2300 < Re < 1e4, as hx_sim.py."""
    f, Nu = gnielinski(Re, Pr)
    if Re < 10000:
        g = (Re - 2300) / 7700
        Nu = (1 - g) * nu_lam(2300.0) + g * gnielinski(1e4, Pr)[1]
    return f, Nu

def nu_tube_lam(Re, Pr, D, Ldev):          # Edwards (course equation sheet), developing, T_s const
    Gz = Re * Pr * D / Ldev
    return 3.66 + 0.065 * Gz / (1 + 0.04 * Gz ** (2 / 3))

def nu_annulus_lam(Re, Pr, Dh, kap, Ldev):  # VDI Heat Atlas G2, inner wall heated, outer insulated
    Gz = Re * Pr * Dh / Ldev
    n1 = 3.66 + 1.2 * kap ** -0.8
    n2 = 1.615 * (1 + 0.14 * kap ** -0.5) * Gz ** (1 / 3)
    n3 = (2 / (1 + 22 * Pr)) ** (1 / 6) * Gz ** 0.5
    return (n1 ** 3 + n2 ** 3 + n3 ** 3) ** (1 / 3)

def annulus_fRe(kap):                        # exact laminar fRe for a concentric annulus (Shah & London)
    return 64 * (1 - kap) ** 2 / (1 + kap ** 2 - (1 - kap ** 2) / np.log(1 / kap))

# --- helically coiled tubes: Gnielinski (1986) as in VDI Heat Atlas G3; friction Mishra & Gupta (1979)
def coil_Re_crit(dD):
    return 2300 * (1 + 8.6 * dD ** 0.45)

def coil_nu_lam(Re, Pr, dD):
    m = 0.5 + 0.2903 * dD ** 0.194
    return 3.66 + 0.08 * (1 + 0.8 * dD ** 0.9) * Re ** m * Pr ** (1 / 3)

def coil_xi_turb(Re, dD):
    return 0.3164 * Re ** -0.25 + 0.03 * dD ** 0.5

def coil_nu_turb(Re, Pr, dD):
    xi = coil_xi_turb(Re, dD)
    return (xi / 8) * Re * Pr / (1 + 12.7 * np.sqrt(xi / 8) * (Pr ** (2 / 3) - 1))

def coil_nu(Re, Pr, dD):
    Rc = coil_Re_crit(dD)
    if Re <= Rc:
        return coil_nu_lam(Re, Pr, dD)
    if Re >= 2.2e4:
        return coil_nu_turb(Re, Pr, dD)
    g = (2.2e4 - Re) / (2.2e4 - Rc)
    return g * coil_nu_lam(Rc, Pr, dD) + (1 - g) * coil_nu_turb(2.2e4, Pr, dD)

def coil_f(Re, dD):
    """Darcy friction: laminar Mishra-Gupta 64/Re*(1+0.033 log10(De)^4); turbulent Mishra-Gupta/Gnielinski."""
    if Re <= coil_Re_crit(dD):
        De = Re * np.sqrt(dD)
        return 64 / Re * (1 + 0.033 * np.log10(max(De, 1.0)) ** 4)
    return coil_xi_turb(Re, dD)

# --- chevron plates: Martin (1996), VDI Heat Atlas 2010 N6 (via Caleb Bell's MIT-licensed fluids/ht)
def martin_f(Re, phi_deg):
    from fluids.friction import friction_plate_Martin_VDI
    return friction_plate_Martin_VDI(Re, phi_deg)

def martin_nu(Re, Pr, phi_deg):
    from ht.conv_plate import Nu_plate_Martin
    return Nu_plate_Martin(Re, Pr, phi_deg, variant="VDI")

def plate_enlargement(b, pitch):
    X = np.pi * b / pitch
    return (1 + np.sqrt(1 + X ** 2) + 4 * np.sqrt(1 + X ** 2 / 2)) / 6

# --- flat parallel-plate channels (course equation sheet: laminar entry, parallel plates)
def nu_plates_lam(Re, Pr, Dh, L):
    Gz = Dh / L * Re * Pr
    return 7.54 + 0.03 * Gz / (1 + 0.016 * Gz ** (2 / 3))

# ----------------------------------------------------------------------------------- 1-D counterflow solver
def solve_counterflow(L, hot, cold, Rw, duty=DUTY, N=120, Rf_h=0.0, Rf_c=0.0, P_h=None, P_c=None,
                      dp_minor=None):
    """March hot (+x, enters at x=0) and cold (enters at x=L), RK4, shooting on Tc(0) by bisection.
    hot/cold: side callables; Rw: wall resistance per metre [m K/W]; Rf_*: fouling [m2 K/W] with wetted
    perimeters P_* [m] (area per metre). dp_minor: callable(results)->(dph, dpc) extra losses [Pa]."""
    mh, mc = mass_flows(duty)
    Thi, Tci = duty["Thi"], duty["Tci"]
    dx = L / N

    def ua(Th, Tc):
        sh, sc = hot(Th, mh), cold(Tc, mc)
        R = 1 / sh["hP"] + 1 / sc["hP"] + Rw
        if Rf_h:
            R += Rf_h / P_h
        if Rf_c:
            R += Rf_c / P_c
        return 1 / R, sh, sc

    def rhs(y):
        u = ua(y[0], y[1])[0] * (y[0] - y[1])
        return np.array([-u / (mh * props(y[0])[1]), -u / (mc * props(y[1])[1])])

    def march(Tc0):
        y = np.array([Thi, Tc0])
        out = [y]
        for _ in range(N):
            k1 = rhs(y); k2 = rhs(y + dx / 2 * k1); k3 = rhs(y + dx / 2 * k2); k4 = rhs(y + dx * k3)
            y = y + dx / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            out.append(y)
        return np.array(out)

    lo, hi = Tci, Thi
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if march(mid)[-1, 1] < Tci else (lo, mid)
    P = march(0.5 * (lo + hi))
    Th, Tc = P[:, 0], P[:, 1]
    Tho, Tco = Th[-1], Tc[0]
    Qh = mh * (enthalpy(Thi) - enthalpy(Tho))
    Qc = mc * (enthalpy(Tco) - enthalpy(Tci))
    loc = [ua(a, b) for a, b in P]
    UAp = np.array([l[0] for l in loc])
    dph = np.trapezoid([l[1]["dpdx"] for l in loc], dx=dx)
    dpc = np.trapezoid([l[2]["dpdx"] for l in loc], dx=dx)
    Cmin = min(mh * props(Thi)[1], mc * props(Tci)[1])
    r = dict(Th_out=Tho, Tc_out=Tco, Q=Qh, Qc=Qc, eff=Qh / (Cmin * (Thi - Tci)), UA=np.trapezoid(UAp, dx=dx),
             NTU=np.trapezoid(UAp, dx=dx) / Cmin, dp_h_core=dph, dp_c_core=dpc, x=np.linspace(0, L, N + 1),
             Th=Th, Tc=Tc, hot_mid=loc[N // 2][1], cold_mid=loc[N // 2][2], L=L)
    if dp_minor:
        mh_, mc_ = dp_minor(r)
    else:
        mh_, mc_ = 0.0, 0.0
    r.update(dp_h=dph + mh_, dp_c=dpc + mc_)
    Vh, Vc = duty["Vh"] / 6e4, duty["Vc"] / 6e4
    r["W_pump"] = Vh * r["dp_h"] + Vc * r["dp_c"]
    return r

def length_for(target_Tho, make, Lmin=0.05, Lmax=50.0, tol=1e-4, **kw):
    """Bisection on length so that Th_out = target. make(L) -> kwargs for solve_counterflow."""
    lo, hi = Lmin, Lmax
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        r = solve_counterflow(mid, **make(mid), **kw)
        lo, hi = (lo, mid) if r["Th_out"] < target_Tho else (mid, hi)
        if hi - lo < tol * mid:
            break
    return 0.5 * (lo + hi)

# ----------------------------------------------------------------------------------- effectiveness-NTU (fast)
def eps_counter(NTU, c):
    NTU = np.asarray(NTU, float)
    with np.errstate(over="ignore", invalid="ignore"):
        e = np.where(np.abs(1 - c) < 1e-9, NTU / (1 + NTU),
                     (1 - np.exp(-NTU * (1 - c))) / (1 - c * np.exp(-NTU * (1 - c))))
    return e

# ----------------------------------------------------------------------------------- fast rating (sweeps)
def rate_fast(L, hot, cold, Rw, duty=DUTY, Rf_h=0.0, Rf_c=0.0, P_h=None, P_c=None, dp_minor=None, n_iter=3):
    """Lumped eps-NTU counterflow rating with properties at the stream mean temperatures (iterated).
    Same side models as solve_counterflow; used for design sweeps, optima re-checked by marching."""
    mh, mc = mass_flows(duty)
    Thi, Tci = duty["Thi"], duty["Tci"]
    Thm, Tcm = Thi - 10.0, Tci + 10.0
    for _ in range(n_iter):
        sh, sc = hot(Thm, mh), cold(Tcm, mc)
        R = 1 / sh["hP"] + 1 / sc["hP"] + Rw
        if Rf_h:
            R += Rf_h / P_h
        if Rf_c:
            R += Rf_c / P_c
        UA = L / R
        Ch, Cc = mh * props(Thm)[1], mc * props(Tcm)[1]
        Cmin, Cmax = min(Ch, Cc), max(Ch, Cc)
        NTU = UA / Cmin
        eps = float(eps_counter(NTU, Cmin / Cmax))
        Q = eps * Cmin * (Thi - Tci)
        Tho, Tco = Thi - Q / Ch, Tci + Q / Cc
        Thm, Tcm = 0.5 * (Thi + Tho), 0.5 * (Tci + Tco)
    r = dict(Th_out=Tho, Tc_out=Tco, Q=Q, eff=eps, UA=UA, NTU=NTU, dp_h_core=sh["dpdx"] * L,
             dp_c_core=sc["dpdx"] * L, hot_mid=sh, cold_mid=sc, L=L)
    mh_, mc_ = dp_minor(r) if dp_minor else (0.0, 0.0)
    r.update(dp_h=r["dp_h_core"] + mh_, dp_c=r["dp_c_core"] + mc_)
    r["W_pump"] = duty["Vh"] / 6e4 * r["dp_h"] + duty["Vc"] / 6e4 * r["dp_c"]
    return r
