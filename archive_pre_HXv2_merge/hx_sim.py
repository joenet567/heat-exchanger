"""1-D steady conjugate model of a tube-in-tube water-water heat exchanger (41057 mini-project)."""
import numpy as np
import matplotlib.pyplot as plt

HO_FACTOR = 1.0            # multiplier on annulus h (lab found 2.4 +/- 0.2 on the 4 mm rig)
N = 200                    # cells along L
Di, Do, K_W = 0.010, 0.012, 15.0   # tube ID, OD, 316L conductivity
CASES = {  # L [m], gap [m], hot/cold [L/min], inlet temps [C], flow arrangement, Ldev = development length per section [m]
    "D3":          dict(L=4.46, gap=1e-3, Vh=4, Vc=3, Thi=60, Tci=20, flow="counter", Ldev=0.829),
    "D3_parallel": dict(L=4.46, gap=1e-3, Vh=4, Vc=3, Thi=60, Tci=20, flow="parallel", Ldev=0.829),
    "Rig_C4":      dict(L=0.58, gap=4e-3, Vh=4, Vc=3, Thi=60, Tci=20, flow="counter", Ldev=0.29),
}

# water properties: Props sheet of HX_Analytical_Model_v4.xlsx, linear interpolation, T 5..95 C step 5
_T = np.arange(5, 100, 5.0)
_rho = np.array([999.97, 999.7, 999.1, 998.21, 997.05, 995.65, 994.03, 992.22, 990.21, 988.04, 985.69, 983.2, 980.55, 977.76, 974.84, 971.79, 968.61, 965.31, 961.89])
_cp = np.array([4205, 4195.2, 4188.5, 4184.1, 4181.3, 4179.8, 4179.3, 4179.4, 4180.1, 4181.3, 4183, 4185, 4187.3, 4190.1, 4193.2, 4196.8, 4200.7, 4205.2, 4210.2])
_k = np.array([.5678, .5788, .5888, .598, .6065, .6144, .6217, .6285, .6348, .6406, .646, .651, .6556, .6598, .6636, .667, .6701, .6728, .6752])
_mu = np.array([1.5182e-3, 1.3059e-3, 1.1376e-3, 1.0016e-3, 8.9002e-4, 7.9722e-4, 7.1913e-4, 6.5273e-4, 5.9577e-4, 5.4652e-4, 5.0362e-4, 4.6604e-4, 4.329e-4, 4.0355e-4, 3.7742e-4, 3.5405e-4, 3.3308e-4, 3.1418e-4, 2.9709e-4])
_Hc = np.concatenate([[0], np.cumsum((_cp[1:] + _cp[:-1]) / 2 * 5)])   # cumulative trapezoid of cp

def enthalpy(T):           # J/kg, exact integral of the piecewise-linear cp
    T = np.clip(T, 5, 95); i = min(int((T - 5) // 5), 17); d = T - _T[i]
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

def annulus_side(T, m, Dsh, Ldev):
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
    return HO_FACTOR * Nu * k / Dh, f, m / (rho * A), rho, Dh

def UA(Th, Tc, mh, mc, Dsh, Ldev):  # conductance per metre, referenced to tube OD
    hi, ho = tube_side(Th, mh, Ldev)[0], annulus_side(Tc, mc, Dsh, Ldev)[0]
    R = 1 / (hi * np.pi * Di) + np.log(Do / Di) / (2 * np.pi * K_W) + 1 / (ho * np.pi * Do)
    return 1 / R, hi, ho

def solve(L, gap, Vh, Vc, Thi, Tci, flow, Ldev):
    Dsh = Do + 2 * gap
    mh, mc = Vh / 6e4 * props(Thi)[0], Vc / 6e4 * props(Tci)[0]
    s = -1 if flow == "counter" else 1        # sign of dTc/dx (counter: cold flows toward -x)
    dx = L / N

    def rhs(y):
        u = UA(y[0], y[1], mh, mc, Dsh, Ldev)[0] * (y[0] - y[1])
        return np.array([-u / (mh * props(y[0])[1]), s * u / (mc * props(y[1])[1])])

    def march(Tc0):
        y, out = np.array([Thi, Tc0]), [np.array([Thi, Tc0])]
        for _ in range(N):
            k1 = rhs(y); k2 = rhs(y + dx / 2 * k1); k3 = rhs(y + dx / 2 * k2); k4 = rhs(y + dx * k3)
            y = y + dx / 6 * (k1 + 2 * k2 + 2 * k3 + k4); out.append(y)
        return np.array(out)

    if flow == "parallel":
        P = march(Tci)
    else:                                      # shoot on Tc(x=0) so that Tc(L)=Tci
        lo, hi = Tci, Thi
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if march(mid)[-1, 1] < Tci else (lo, mid)
        P = march((lo + hi) / 2)
    Th, Tc = P[:, 0], P[:, 1]
    Tho, Tco = Th[-1], (Tc[0] if flow == "counter" else Tc[-1])
    Qh = mh * (enthalpy(Thi) - enthalpy(Tho))
    Qc = mc * (enthalpy(Tco) - enthalpy(Tci))
    ua = np.array([UA(a, b, mh, mc, Dsh, Ldev) for a, b in P])
    hi_, ho_ = ua[:, 1].mean(), ua[:, 2].mean()
    Uo = np.trapezoid(ua[:, 0], dx=dx) / L / (np.pi * Do)
    Cmin = min(mh * props(Thi)[1], mc * props(Tci)[1])
    ft, vt, rt = tube_side(Th.mean(), mh, Ldev)[1:]
    fa, va, ra, Dh = annulus_side(Tc.mean(), mc, Dsh, Ldev)[1:]
    return dict(Th_out=Tho, Tc_out=Tco, Q=Qh, Qc=Qc, eff=Qh / (Cmin * (Thi - Tci)), h_i=hi_, h_o=ho_, U_o=Uo,
                dp_hot=ft * L / Di * rt * vt ** 2 / 2, dp_cold=fa * L / Dh * ra * va ** 2 / 2,
                x=np.linspace(0, L, N + 1), Th=Th, Tc=Tc,
                # thermocouples: T1 inlet, T2 outlet, T3 midpoint
                Th1=Th[0], Th2=Th[-1], Th3=Th[N // 2],
                Tc1=Tc[-1] if flow == "counter" else Tc[0], Tc2=Tco, Tc3=Tc[N // 2])

KEYS = ["Th_out", "Tc_out", "Q", "eff", "h_i", "h_o", "U_o", "dp_hot", "dp_cold"]
def show(name, r):
    print(f"{name:22s}" + " ".join(f"{k}={r[k]:.4g}" for k in KEYS))
    print("  hot T1/T2/T3 = " + "/".join(f"{r[f'Th{i}']:.1f}" for i in (1, 2, 3)) + "  cold T1/T2/T3 = " + "/".join(f"{r[f'Tc{i}']:.1f}" for i in (1, 2, 3)))

if __name__ == "__main__":
    R = {n: solve(**c) for n, c in CASES.items()}
    for n in ("D3", "D3_parallel"):
        show(n, R[n])
    print("Rig_C4 ref: Th_out 54.9, Tc_out 24.9-25.3, Q 1169-1281 W")
    show("Rig_C4 HO=1.0", R["Rig_C4"])
    HO_FACTOR = 2.4
    R["Rig_C4 x2.4"] = solve(**CASES["Rig_C4"])
    show("Rig_C4 HO=2.4", R["Rig_C4 x2.4"])
    HO_FACTOR = 1.0

    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for n, c in (("D3", "-"), ("D3_parallel", "--")):
        ax[0].plot(R[n]["x"], R[n]["Th"], "r" + c, label=f"Th {n}"); ax[0].plot(R[n]["x"], R[n]["Tc"], "b" + c, label=f"Tc {n}")
    for n, c in (("Rig_C4", "-"), ("Rig_C4 x2.4", "--")):
        ax[1].plot(R[n]["x"], R[n]["Th"], "r" + c, label=f"Th {n}"); ax[1].plot(R[n]["x"], R[n]["Tc"], "b" + c, label=f"Tc {n}")
    def mark(a, n, flow):      # thermocouple markers; labels follow inlet/outlet/mid, not x position
        r = R[n]; ic = N if flow == "counter" else 0
        for T, col, idx in (("Th", "r", (0, N, N // 2)), ("Tc", "b", (ic, N - ic, N // 2))):
            for lab, i in zip(("T1", "T2", "T3"), idx):
                a.plot(r["x"][i], r[T][i], col + "o", ms=3)
                a.annotate(lab, (r["x"][i], r[T][i]), textcoords="offset points", xytext=(3, 3), fontsize=6, color=col)
    for a, ns in zip(ax, (("D3", "D3_parallel"), ("Rig_C4", "Rig_C4 x2.4"))):
        for n in ns:
            mark(a, n, CASES[n.split(" ")[0]]["flow"])
    for a, t in zip(ax, ("D3 (4.46 m, 1 mm gap)", "Rig C4 (0.58 m, 4 mm gap)")):
        a.set(xlabel="x [m]", ylabel="T [C]", title=t); a.legend(fontsize=7); a.grid(alpha=.3)
    fig.tight_layout(); fig.savefig("hx_sim.png", dpi=150)

    for r in R.values():
        assert abs(r["Q"] - r["Qc"]) / r["Q"] < 0.005, "energy balance"
    assert 38 <= R["D3"]["Th_out"] <= 42, "D3 counter Th_out"
    assert R["D3_parallel"]["Th_out"] > 42, "parallel Th_out"
    print("all asserts passed")
    plt.show()
