"""1-D steady conjugate model of the 41057 mini-project heat exchangers.

  D3     : tube-in-tube hairpin (benchmark design), correlations as the analytical model
  HX-v2  : 3D-printed 316L gyroid-lattice cartridge (enhanced design). Lattice friction factor and Nusselt
           number come from periodic unit-cell CFD (OpenFOAM v1912, see HX-v2 branch/03_cfd).
  Rig_C4 : TD360a lab rig at the C4 test conditions
Both designs use the same water properties, the same RK4 marching and the same counter-flow shooting method.
"""
import os, sys, warnings
import numpy as np
import matplotlib.pyplot as plt

HO_FACTOR = 1.0            # multiplier on annulus h (lab found 2.4 +/- 0.2 on the 4 mm rig)
N = 200                    # cells along L
Di, Do, K_W = 0.010, 0.012, 15.0   # tube ID, OD, 316L conductivity
# Minor losses (same rule as the workbook, Design_Sizing rows 18-19): sum K = 1.5 for entry/exit and headers
# + 0.4 per 180-degree U-bend (R/D = 2.5), applied to each stream's channel velocity head.
K_ENTRY, K_BEND = 1.5, 0.4
CASES = {  # L [m], gap [m], hot/cold [L/min], inlet temps [C], flow arrangement, Ldev = development length per section [m],
           # Ksum = minor-loss coefficient per stream
    "D3":          dict(L=4.46, gap=1e-3, Vh=4, Vc=3, Thi=60, Tci=20, flow="counter", Ldev=0.829, Ksum=K_ENTRY + 4 * K_BEND),
    "D3_parallel": dict(L=4.46, gap=1e-3, Vh=4, Vc=3, Thi=60, Tci=20, flow="parallel", Ldev=0.829, Ksum=K_ENTRY + 4 * K_BEND),
    "Rig_C4":      dict(L=0.58, gap=4e-3, Vh=4, Vc=3, Thi=60, Tci=20, flow="counter", Ldev=0.29, Ksum=K_ENTRY),
}

# water properties: Props sheet of HX_Analytical_Model_v5.xlsx, linear interpolation, T 5..95 C step 5
_T = np.arange(5, 100, 5.0)
_rho = np.array([999.97, 999.7, 999.1, 998.21, 997.05, 995.65, 994.03, 992.22, 990.21, 988.04, 985.69, 983.2, 980.55, 977.76, 974.84, 971.79, 968.61, 965.31, 961.89])
_cp = np.array([4205, 4195.2, 4188.5, 4184.1, 4181.3, 4179.8, 4179.3, 4179.4, 4180.1, 4181.3, 4183, 4185, 4187.3, 4190.1, 4193.2, 4196.8, 4200.7, 4205.2, 4210.2])
_k = np.array([.5678, .5788, .5888, .598, .6065, .6144, .6217, .6285, .6348, .6406, .646, .651, .6556, .6598, .6636, .667, .6701, .6728, .6752])
_mu = np.array([1.5182e-3, 1.3059e-3, 1.1376e-3, 1.0016e-3, 8.9002e-4, 7.9722e-4, 7.1913e-4, 6.5273e-4, 5.9577e-4, 5.4652e-4, 5.0362e-4, 4.6604e-4, 4.329e-4, 4.0355e-4, 3.7742e-4, 3.5405e-4, 3.3308e-4, 3.1418e-4, 2.9709e-4])
_Hc = np.concatenate([[0], np.cumsum((_cp[1:] + _cp[:-1]) / 2 * 5)])   # cumulative trapezoid of cp

def enthalpy(T):           # J/kg, exact integral of the piecewise-linear cp
    T = np.clip(T, 5, 95); i = np.clip(((T - 5) // 5).astype(int), 0, len(_T) - 2); d = T - _T[i]
    return _Hc[i] + _cp[i] * d + 0.5 * (_cp[i + 1] - _cp[i]) / 5 * d * d

def props(T):
    rho, cp, k, mu = (np.interp(T, _T, p) for p in (_rho, _cp, _k, _mu))
    return rho, cp, k, mu, mu * cp / k

def gnielinski(Re, Pr):
    f = (0.790 * np.log(Re) - 1.64) ** -2
    return f, (f / 8) * (Re - 1000) * Pr / (1 + 12.7 * np.sqrt(f / 8) * (Pr ** (2 / 3) - 1))

def blend(Re, Pr, nu_lam):  # nu_lam(Re) -> laminar Nu; VDI/Gnielinski 2013 transition blend, f = Petukhov for Re>=2300
    f, Nu = gnielinski(Re, Pr)
    if Re < 10000:
        g = (Re - 2300) / 7700
        Nu = (1 - g) * nu_lam(2300.0) + g * gnielinski(1e4, Pr)[1]
    return f, Nu

def tube_side(T, m, Ldev):       # returns h, friction factor, velocity, rho
    rho, cp, k, mu, Pr = props(T)
    Re = 4 * m / (np.pi * Di * mu)
    lam = lambda R: (lambda Gz: 3.66 + 0.065 * Gz / (1 + 0.04 * Gz ** (2 / 3)))(R * Pr * Di / Ldev)   # Edwards
    f, Nu = (64 / Re, lam(Re)) if Re < 2300 else blend(Re, Pr, lam)
    return Nu * k / Di, f, m / (rho * np.pi * Di ** 2 / 4), rho

def annulus_side(T, m, Dsh, Ldev, ho_factor=None):
    rho, cp, k, mu, Pr = props(T)
    Dh, A, kap = Dsh - Do, np.pi * (Dsh ** 2 - Do ** 2) / 4, Do / Dsh
    Re = m * Dh / (A * mu)
    def lam(R):                  # VDI Heat Atlas G2, inner wall heated, developing
        Gz = R * Pr * Dh / Ldev
        n1, n2 = 3.66 + 1.2 * kap ** -0.8, 1.615 * (1 + 0.14 * kap ** -0.5) * Gz ** (1 / 3)
        n3 = (2 / (1 + 22 * Pr)) ** (1 / 6) * Gz ** 0.5
        return (n1 ** 3 + n2 ** 3 + n3 ** 3) ** (1 / 3)
    fRe = 64 * (1 - kap) ** 2 / (1 + kap ** 2 - (1 - kap ** 2) / np.log(1 / kap))
    f, Nu = (fRe / Re, lam(Re)) if Re < 2300 else blend(Re, Pr, lam)
    return (HO_FACTOR if ho_factor is None else ho_factor) * Nu * k / Dh, f, m / (rho * A), rho, Dh

def UA(Th, Tc, mh, mc, Dsh, Ldev, ho_factor=None):  # conductance per metre, referenced to tube OD
    hi, ho = tube_side(Th, mh, Ldev)[0], annulus_side(Tc, mc, Dsh, Ldev, ho_factor)[0]
    R = 1 / (hi * np.pi * Di) + np.log(Do / Di) / (2 * np.pi * K_W) + 1 / (ho * np.pi * Do)
    return 1 / R, hi, ho

def march_profile(ua_fn, L, mh, mc, Thi, Tci, flow, n=None):
    """RK4 along x (hot enters at x=0). Counter flow: bisection on Tc(x=0) until Tc(L) = Tci."""
    n = n or N
    s = -1 if flow == "counter" else 1        # sign of dTc/dx (counter: cold flows toward -x)
    dx = L / n

    def rhs(y):
        u = ua_fn(y[0], y[1]) * (y[0] - y[1])
        return np.array([-u / (mh * props(y[0])[1]), s * u / (mc * props(y[1])[1])])

    def march(Tc0):
        y, out = np.array([Thi, Tc0]), [np.array([Thi, Tc0])]
        for _ in range(n):
            k1 = rhs(y); k2 = rhs(y + dx / 2 * k1); k3 = rhs(y + dx / 2 * k2); k4 = rhs(y + dx * k3)
            y = y + dx / 6 * (k1 + 2 * k2 + 2 * k3 + k4); out.append(y)
        return np.array(out)

    if flow == "parallel":
        return march(Tci)
    lo, hi = Tci, Thi
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if march(mid)[-1, 1] < Tci else (lo, mid)
    return march((lo + hi) / 2)

def solve(L, gap, Vh, Vc, Thi, Tci, flow, Ldev, Ksum=0.0, ho_factor=None):
    Dsh = Do + 2 * gap
    mh, mc = Vh / 6e4 * props(Thi)[0], Vc / 6e4 * props(Tci)[0]
    dx = L / N
    P = march_profile(lambda a, b: UA(a, b, mh, mc, Dsh, Ldev, ho_factor)[0], L, mh, mc, Thi, Tci, flow)
    Th, Tc = P[:, 0], P[:, 1]
    Tho, Tco = Th[-1], (Tc[0] if flow == "counter" else Tc[-1])
    Qh = mh * (enthalpy(Thi) - enthalpy(Tho))
    Qc = mc * (enthalpy(Tco) - enthalpy(Tci))
    ua = np.array([UA(a, b, mh, mc, Dsh, Ldev, ho_factor) for a, b in P])
    hi_, ho_ = ua[:, 1].mean(), ua[:, 2].mean()
    Uo = np.trapezoid(ua[:, 0], dx=dx) / L / (np.pi * Do)
    Cmin = min(mh * props(Thi)[1], mc * props(Tci)[1])
    ft, vt, rt = tube_side(Th.mean(), mh, Ldev)[1:]
    fa, va, ra, Dh = annulus_side(Tc.mean(), mc, Dsh, Ldev, ho_factor)[1:]
    return dict(Th_out=Tho, Tc_out=Tco, Q=Qh, Qc=Qc, eff=Qh / (Cmin * (Thi - Tci)), h_i=hi_, h_o=ho_, U_o=Uo,
                UA_tot=np.trapezoid(ua[:, 0], dx=dx),
                dp_hot=ft * L / Di * rt * vt ** 2 / 2, dp_cold=fa * L / Dh * ra * va ** 2 / 2,           # friction only
                dp_hot_total=(ft * L / Di + Ksum) * rt * vt ** 2 / 2, dp_cold_total=(fa * L / Dh + Ksum) * ra * va ** 2 / 2,
                W_pump=Vh / 6e4 * (ft * L / Di + Ksum) * rt * vt ** 2 / 2 + Vc / 6e4 * (fa * L / Dh + Ksum) * ra * va ** 2 / 2,
                v_hot=vt, v_cold=va,
                x=np.linspace(0, L, N + 1), Th=Th, Tc=Tc,
                # thermocouples: T1 inlet, T2 outlet, T3 midpoint
                Th1=Th[0], Th2=Th[-1], Th3=Th[N // 2],
                Tc1=Tc[-1] if flow == "counter" else Tc[0], Tc2=Tco, Tc3=Tc[N // 2])

# ======================================================================= HX-v2: gyroid lattice cartridge
# Geometry (316L, laser powder-bed fusion). Wastewater in labyrinth A (axial, cone plenums), clean water in
# labyrinth B (ring manifolds and shell windows over the two header zones of length L_hdr).
GYR = dict(D=0.075, L=0.28, a=5.5e-3, phiA=0.40, phiB=0.25, L_hdr=0.01875, d_port=0.015,
           K_hot=1.5, K_cold=2.0, hdr_factor=0.5)
# level-set geometry of the gyroid sheet at (phiA, phiB) = (0.40, 0.25), per unit cell size a
# (surface area per volume of labyrinth A, of labyrinth B, of the wall mid-surface; mean wall thickness)
SA_a, SB_a, SMID_a, TEFF_a = 3.0373721864458334, 2.722745133368191, 3.062392898477524, 0.11428971121700397
# unit-cell CFD, gyroid labyrinth phi = 0.40 (Re and Nu on D_h; Nu from the time-mean flow above Re 60 = design basis)
CFD_RE = np.array([10.0266, 20.0532, 35.0931, 60.1596, 99.8536, 150.4115, 299.5608])
CFD_F = np.array([19.3025, 11.1832, 7.81548, 5.64931, 4.44404, 4.39710, 3.61658])
CFD_NU3 = np.array([5.79601, 6.17630, 7.80648, 10.21531, 13.37147, 13.75961, 17.16224])   # Pr 3
CFD_NU7 = np.array([5.90264, 6.46394, 8.90927, 11.87805, 15.94483, 16.53227, 20.63536])   # Pr 7
# steady fits at other porosities (Re 10-60): f = C1/Re + C2*Re^m ; Nu = Nu0 + C*Re^m*Pr^n -> porosity correction
FIT = {0.30: ((157.320, 4.23185, -0.078711), (4.64536, 0.0088120, 1.48203, 0.39639)),
       0.40: ((150.377, 6.18768, -0.163510), (5.25375, 0.0110411, 1.39609, 0.36092)),
       0.50: ((142.442, 13.0730, -0.346867), (6.17240, 0.0094678, 1.35357, 0.36132))}

def _pchip_slopes(x, y):   # Fritsch-Carlson monotone cubic slopes (same as scipy PchipInterpolator)
    h, m = np.diff(x), np.diff(y) / np.diff(x)
    d = np.zeros(len(x))
    for k in range(1, len(x) - 1):
        if m[k - 1] * m[k] > 0:
            w1, w2 = 2 * h[k] + h[k - 1], h[k] + 2 * h[k - 1]
            d[k] = (w1 + w2) / (w1 / m[k - 1] + w2 / m[k])
    def edge(h0, h1, m0, m1):
        e = ((2 * h0 + h1) * m0 - h0 * m1) / (h0 + h1)
        if np.sign(e) != np.sign(m0):
            return 0.0
        return 3 * m0 if (np.sign(m0) != np.sign(m1) and abs(e) > abs(3 * m0)) else e
    d[0], d[-1] = edge(h[0], h[1], m[0], m[1]), edge(h[-1], h[-2], m[-1], m[-2])
    return d

_LX = np.log(CFD_RE)
_TAB = {k: (np.log(v), _pchip_slopes(_LX, np.log(v))) for k, v in (("f", CFD_F), ("Nu3", CFD_NU3), ("Nu7", CFD_NU7))}

def _interp(key, Re):      # monotone interpolation in log-log, held constant outside the CFD range (Re 10-300)
    x = np.clip(np.log(Re), _LX[0], _LX[-1]); y, d = _TAB[key]
    k = int(np.clip(np.searchsorted(_LX, x) - 1, 0, len(_LX) - 2)); h = _LX[k + 1] - _LX[k]; t = (x - _LX[k]) / h
    return float(np.exp((2 * t**3 - 3 * t**2 + 1) * y[k] + (t**3 - 2 * t**2 + t) * h * d[k]
                        + (-2 * t**3 + 3 * t**2) * y[k + 1] + (t**3 - t**2) * h * d[k + 1]))

def _porosity_ratio(phi, Re, Pr, key):   # steady-fit ratio fit(phi)/fit(0.40) at min(Re, 60); phi held in 0.30-0.50
    ps = sorted(FIT)
    if not ps[0] <= phi <= ps[-1]:
        warnings.warn(f"porosity {phi} outside fitted range {ps[0]}-{ps[-1]}, clamped")
    phi = float(np.clip(phi, ps[0], ps[-1])); R = min(Re, 60.0)
    val = lambda p: (FIT[p][0][0] / R + FIT[p][0][1] * R ** FIT[p][0][2]) if key == "f" else \
                    (FIT[p][1][0] + FIT[p][1][1] * R ** FIT[p][1][2] * Pr ** FIT[p][1][3])
    i = int(np.clip(np.searchsorted(ps, phi) - 1, 0, len(ps) - 2)); w = (phi - ps[i]) / (ps[i + 1] - ps[i])
    return ((1 - w) * val(ps[i]) + w * val(ps[i + 1])) / val(0.40)

def f_lattice(Re, phi):
    return _interp("f", Re) * _porosity_ratio(phi, Re, 5.0, "f")

def nu_lattice(Re, Pr, phi):
    n3, n7 = _interp("Nu3", Re), _interp("Nu7", Re)
    return n3 * (Pr / 3) ** (np.log(n7 / n3) / np.log(7 / 3)) * _porosity_ratio(phi, Re, Pr, "Nu")

def gyroid_geometry(g=GYR):
    Afr = np.pi * g["D"] ** 2 / 4
    SvA, SvB, Svm = SA_a / g["a"], SB_a / g["a"], SMID_a / g["a"]          # m2 per m3 of core
    return dict(Afr=Afr, SvA=SvA, SvB=SvB, Svm=Svm, DhA=4 * g["phiA"] / SvA, DhB=4 * g["phiB"] / SvB,
                t_eff=TEFF_a * g["a"], A_wall=Svm * Afr * g["L"])

def lattice_side(T, m, phi, Sv, Dh, Afr):   # h, Darcy f, interstitial u, rho, Re, dp/dx, wetted area per metre
    rho, cp, k, mu, Pr = props(T)
    u = m / (rho * phi * Afr); Re = rho * u * Dh / mu
    f, Nu = f_lattice(Re, phi), nu_lattice(Re, Pr, phi)
    return dict(h=Nu * k / Dh, f=f, u=u, rho=rho, Re=Re, dpdx=f / Dh * rho * u ** 2 / 2, P=Sv * Afr)

def solve_gyroid(Vh=4, Vc=3, Thi=60, Tci=20, g=GYR, Rf_h=0.0, Rf_c=0.0, n=None, L=None):
    n = n or N
    L = L or g["L"]
    G = gyroid_geometry(g)
    mh, mc = Vh / 6e4 * props(Thi)[0], Vc / 6e4 * props(Tci)[0]
    Rw = G["t_eff"] / (K_W * G["Svm"] * G["Afr"])            # wall resistance per metre [m K/W]
    def sides(Th, Tc):
        return (lattice_side(Th, mh, g["phiA"], G["SvA"], G["DhA"], G["Afr"]),
                lattice_side(Tc, mc, g["phiB"], G["SvB"], G["DhB"], G["Afr"]))
    def ua(Th, Tc):
        sh, sc = sides(Th, Tc)
        return 1 / (1 / (sh["h"] * sh["P"]) + Rf_h / sh["P"] + Rw + Rf_c / sc["P"] + 1 / (sc["h"] * sc["P"]))
    P = march_profile(ua, L, mh, mc, Thi, Tci, "counter", n)
    Th, Tc = P[:, 0], P[:, 1]
    dx = L / n
    Qh = mh * (enthalpy(Thi) - enthalpy(Th[-1])); Qc = mc * (enthalpy(Tc[0]) - enthalpy(Tci))
    loc = [sides(a, b) for a, b in P]
    uas = np.array([ua(a, b) for a, b in P])
    dph = np.trapezoid([s[0]["dpdx"] for s in loc], dx=dx); dpc = np.trapezoid([s[1]["dpdx"] for s in loc], dx=dx)
    hm, cm = loc[n // 2]
    Ap = np.pi * g["d_port"] ** 2 / 4
    port_h = g["K_hot"] * props(Thi)[0] * (Vh / 6e4 / Ap) ** 2 / 2 + hm["dpdx"] * 2 * g["L_hdr"]   # ports + header zones
    port_c = (g["K_cold"] * props(Tci)[0] * (Vc / 6e4 / Ap) ** 2 / 2
              + 2 * g["hdr_factor"] * cm["dpdx"] * g["D"] / 2 * max(1.0, g["D"] / (4 * g["L_hdr"])))
    Cmin = min(mh * props(Thi)[1], mc * props(Tci)[1])
    UA_tot = np.trapezoid(uas, dx=dx)
    return dict(Th_out=Th[-1], Tc_out=Tc[0], Q=Qh, Qc=Qc, eff=Qh / (Cmin * (Thi - Tci)), UA_tot=UA_tot,
                NTU=UA_tot / Cmin, U_wall=UA_tot / (G["Svm"] * G["Afr"] * L),
                h_i=np.mean([s[0]["h"] for s in loc]), h_o=np.mean([s[1]["h"] for s in loc]),
                Re_h=hm["Re"], Re_c=cm["Re"], u_h=hm["u"], u_c=cm["u"],
                dp_hot=dph, dp_cold=dpc, dp_hot_total=dph + port_h, dp_cold_total=dpc + port_c,
                W_pump=Vh / 6e4 * (dph + port_h) + Vc / 6e4 * (dpc + port_c),
                x=np.linspace(0, L, n + 1), Th=Th, Tc=Tc, L=L)

def gyroid_length_for(Th_target, n=50, **kw):   # core length that just meets a hot-outlet target (bisection)
    lo, hi = 0.01, 0.6                            # n = 50 cells is already grid-independent (see grid study)
    if not solve_gyroid(L=hi, n=n, **kw)["Th_out"] <= Th_target <= solve_gyroid(L=lo, n=n, **kw)["Th_out"]:
        raise ValueError(f"Th_out target {Th_target} not bracketed by L = {lo}-{hi} m")
    for _ in range(30):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if solve_gyroid(L=mid, n=n, **kw)["Th_out"] < Th_target else (mid, hi)
    return (lo + hi) / 2

KEYS = ["Th_out", "Tc_out", "Q", "eff", "h_i", "h_o", "U_o", "dp_hot", "dp_cold"]
def show(name, r):
    print(f"{name:22s}" + " ".join(f"{k}={r[k]:.4g}" for k in KEYS if k in r))
    if "Th1" in r:
        print("  hot T1/T2/T3 = " + "/".join(f"{r[f'Th{i}']:.1f}" for i in (1, 2, 3)) + "  cold T1/T2/T3 = " + "/".join(f"{r[f'Tc{i}']:.1f}" for i in (1, 2, 3)))

if __name__ == "__main__":
    R = {n: solve(**c) for n, c in CASES.items()}
    for n in ("D3", "D3_parallel"):
        show(n, R[n])
        r = R[n]
        print(f"  dp friction {r['dp_hot']:.0f}/{r['dp_cold']:.0f} Pa, with minor losses (sum K = {CASES[n]['Ksum']:.1f}) "
              f"{r['dp_hot_total']:.0f}/{r['dp_cold_total']:.0f} Pa, pumping (both streams) {r['W_pump']:.2f} W, "
              f"v_tube/v_annulus {r['v_hot']:.2f}/{r['v_cold']:.2f} m/s")
    N0 = N
    for k in (10, 50, 200, 400):
        N = k
        g_ = solve(**CASES["D3"])
        print(f"  grid study D3, N = {k:3d}: Th_out {g_['Th_out']:.3f} C, Tc_out {g_['Tc_out']:.3f} C, Q {g_['Q']:.0f} W, "
              f"dp_c friction {g_['dp_cold'] / 1e3:.2f} kPa, total {g_['dp_cold_total'] / 1e3:.2f} kPa")
    N = N0
    print("Rig_C4 ref: Th_out 54.9, Tc_out 24.9-25.3, Q 1169-1281 W")
    show("Rig_C4 HO=1.0", R["Rig_C4"])
    R["Rig_C4 x2.4"] = solve(**CASES["Rig_C4"], ho_factor=2.4)
    show("Rig_C4 HO=2.4", R["Rig_C4 x2.4"])

    # ---- HX-v2 gyroid cartridge
    G = gyroid_geometry()
    R["HXv2"] = hx = solve_gyroid()
    show("HXv2", hx)
    print(f"  UA {hx['UA_tot']:.0f} W/K, NTU {hx['NTU']:.2f}, Re_h/Re_c {hx['Re_h']:.0f}/{hx['Re_c']:.0f}, "
          f"u_h/u_c {100 * hx['u_h']:.1f}/{100 * hx['u_c']:.1f} cm/s, wall area {G['A_wall']:.3f} m2")
    print(f"  dp core {hx['dp_hot']:.0f}/{hx['dp_cold']:.0f} Pa, with ports+headers {hx['dp_hot_total']:.0f}/"
          f"{hx['dp_cold_total']:.0f} Pa, pumping {hx['W_pump']:.3f} W")
    hf = solve_gyroid(Rf_h=0.0004, Rf_c=0.0001)
    print(f"  fouled (R''f 0.0004 + 0.0001): eff {hf['eff']:.3f}, Q {hf['Q']:.0f} W")
    L40 = gyroid_length_for(40.0)
    print(f"  core length for Th_out = 40 C (D3 duty): {1e3 * L40:.1f} mm")
    for k in (10, 50, 200, 400):
        g_ = solve_gyroid(n=k)
        print(f"  grid study HX-v2, N = {k:3d}: Th_out {g_['Th_out']:.3f} C, Tc_out {g_['Tc_out']:.3f} C, Q {g_['Q']:.1f} W")

    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    for n, c in (("D3", "-"), ("D3_parallel", "--")):
        ax[0].plot(R[n]["x"], R[n]["Th"], "r" + c, label=f"Th {n}"); ax[0].plot(R[n]["x"], R[n]["Tc"], "b" + c, label=f"Tc {n}")
    for n, c in (("HXv2", "-"), ("D3", "--")):
        r = R[n]; xn = r["x"] / r["x"][-1]
        lab = "HX-v2 gyroid (0.28 m)" if n == "HXv2" else "D3 hairpin (4.46 m)"
        ax[1].plot(xn, r["Th"], "r" + c, label=f"Th {lab}"); ax[1].plot(xn, r["Tc"], "b" + c, label=f"Tc {lab}")
    for n, c in (("Rig_C4", "-"), ("Rig_C4 x2.4", "--")):
        ax[2].plot(R[n]["x"], R[n]["Th"], "r" + c, label=f"Th {n}"); ax[2].plot(R[n]["x"], R[n]["Tc"], "b" + c, label=f"Tc {n}")
    def mark(a, n, flow):      # thermocouple markers; labels follow inlet/outlet/mid, not x position
        r = R[n]; ic = N if flow == "counter" else 0
        for T, col, idx in (("Th", "r", (0, N, N // 2)), ("Tc", "b", (ic, N - ic, N // 2))):
            for lab, i in zip(("T1", "T2", "T3"), idx):
                a.plot(r["x"][i], r[T][i], col + "o", ms=3)
                a.annotate(lab, (r["x"][i], r[T][i]), textcoords="offset points", xytext=(3, 3), fontsize=6, color=col)
    for a, ns in zip((ax[0], ax[2]), (("D3", "D3_parallel"), ("Rig_C4", "Rig_C4 x2.4"))):
        for n in ns:
            mark(a, n, CASES[n.split(" ")[0]]["flow"])
    for a, t, xl in zip(ax, ("D3 hairpin (4.46 m, 1 mm gap)", "HX-v2 gyroid vs D3, counter flow", "Rig C4 (0.58 m, 4 mm gap)"),
                        ("x [m]", "x / L [-]", "x [m]")):
        a.set(xlabel=xl, ylabel="T [C]", title=t); a.legend(fontsize=7); a.grid(alpha=.3)
    fig.tight_layout(); fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), "hx_sim.png"), dpi=150)

    for r in R.values():
        assert abs(r["Q"] - r["Qc"]) / r["Q"] < 0.005, "energy balance"
    assert 38 <= R["D3"]["Th_out"] <= 42, "D3 counter Th_out"
    assert R["D3_parallel"]["Th_out"] > 42, "parallel Th_out"
    assert 31 <= R["HXv2"]["Th_out"] <= 33, "HX-v2 Th_out"
    print("all asserts passed")
    if "--show" in sys.argv or os.environ.get("HX_SHOW"):
        plt.show()
