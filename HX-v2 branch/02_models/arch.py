"""Architectures for the HX-v2 comparison. Each builder returns dict(hot=, cold=, Rw=, P_h=, P_c=,
dp_minor=, geo=) ready for hxlib.solve_counterflow, plus geometry metrics in 'geo'."""
import numpy as np
from hxlib import (props, K_316L, RHO_316L, DUTY, gnielinski, blend, nu_tube_lam, nu_annulus_lam, annulus_fRe,
                   coil_nu, coil_f, coil_xi_turb, coil_Re_crit, martin_f, martin_nu, plate_enlargement,
                   nu_plates_lam)

PI = np.pi

# ----------------------------------------------------------------------------------- double pipe (hairpin / coil)
def double_pipe(L, Di=0.010, Do=0.012, gap=1e-3, Ldev=0.829, coil_D=None, annulus="low", ts=1e-3,
                K_minor=1.5, n_par=1, kw=K_316L, envelope=None):
    """Tube-in-tube, hot in tube, cold in annulus. coil_D = helix centreline diameter (None: straight legs).
    annulus: 'low' (straight-annulus Nu; curvature only adds friction) or 'high' (coil Nu with D_h)."""
    Dsh = Do + 2 * gap
    Dh, kap = Dsh - Do, Do / Dsh
    Aann, Atube = PI / 4 * (Dsh ** 2 - Do ** 2), PI * Di ** 2 / 4

    def hot(T, m):
        rho, cp, k, mu, Pr = props(T)
        mt = m / n_par
        Re = 4 * mt / (PI * Di * mu)
        if coil_D:
            dD = Di / coil_D
            Nu, f = coil_nu(Re, Pr, dD), coil_f(Re, dD)
        else:
            lam = lambda R: nu_tube_lam(R, Pr, Di, Ldev)
            f, Nu = (64 / Re, lam(Re)) if Re < 2300 else blend(Re, Pr, lam)
        h, u = Nu * k / Di, mt / (rho * Atube)
        return dict(hP=h * PI * Di * n_par, dpdx=f / Di * rho * u ** 2 / 2, Re=Re, h=h, u=u, Nu=Nu)

    def cold(T, m):
        rho, cp, k, mu, Pr = props(T)
        mt = m / n_par
        Re = mt * Dh / (Aann * mu)
        lam = lambda R: nu_annulus_lam(R, Pr, Dh, kap, Ldev)
        f_s, Nu = (annulus_fRe(kap) / Re, lam(Re)) if Re < 2300 else blend(Re, Pr, lam)
        f = f_s
        if coil_D:
            dD = Dh / coil_D
            if Re <= coil_Re_crit(dD):
                De = Re * np.sqrt(dD)
                f = annulus_fRe(kap) / Re * (1 + 0.033 * np.log10(max(De, 1.0)) ** 4)
            else:
                f = coil_xi_turb(Re, dD)
            if annulus == "high":
                Nu = max(Nu, coil_nu(Re, Pr, dD))
        h, u = Nu * k / Dh, mt / (rho * Aann)
        return dict(hP=h * PI * Do * n_par, dpdx=f / Dh * rho * u ** 2 / 2, Re=Re, h=h, u=u, Nu=Nu)

    Rw = np.log(Do / Di) / (2 * PI * kw * n_par)

    def dp_minor(r):
        hm, cm = r["hot_mid"], r["cold_mid"]
        rh, rc = props(DUTY["Thi"])[0], props(DUTY["Tci"])[0]
        return K_minor * rh * hm["u"] ** 2 / 2, K_minor * rc * cm["u"] ** 2 / 2

    Vmetal = (PI / 4 * (Do ** 2 - Di ** 2) + PI / 4 * ((Dsh + 2 * ts) ** 2 - Dsh ** 2)) * L * n_par
    geo = dict(A_o=PI * Do * L * n_par, V_metal=Vmetal, mass=Vmetal * RHO_316L, min_passage_hot=Di,
               min_passage_cold=gap, envelope=envelope)
    return dict(hot=hot, cold=cold, Rw=Rw, P_h=PI * Di * n_par, P_c=PI * Do * n_par, dp_minor=dp_minor, geo=geo)

# ----------------------------------------------------------------------------------- chevron plate HX
def chevron_phe(n, W, Lp, b=2e-3, pitch=7e-3, chevron=60.0, tp=0.4e-3, dport=16e-3, kw=K_316L, K_port=1.5,
                frame=0.015, t_end=3e-3):
    """n channels per side (2n channels, 2n-1 heat-transfer plates), effective width W, port-to-port length Lp.
    Martin (1996)/VDI N6 correlations. chevron = angle between corrugation and flow direction [deg]."""
    Phi = plate_enlargement(b, pitch)
    Dh = 2 * b / Phi
    Ap = (2 * n - 1) * Phi * W            # heat-transfer area per metre of flow length

    def side(T, m):
        rho, cp, k, mu, Pr = props(T)
        u = m / (rho * n * b * W)
        Re = rho * u * Dh / mu
        f, Nu = martin_f(Re, chevron), martin_nu(Re, Pr, chevron)
        h = Nu * k / Dh
        return dict(hP=h * Ap, dpdx=f / Dh * rho * u ** 2 / 2, Re=Re, h=h, u=u, Nu=Nu)

    Rw = tp / (kw * Ap)
    Aport = PI * dport ** 2 / 4

    def dp_minor(r):
        rh, rc = props(DUTY["Thi"])[0], props(DUTY["Tci"])[0]
        uh, uc = DUTY["Vh"] / 6e4 / Aport, DUTY["Vc"] / 6e4 / Aport
        return K_port * rh * uh ** 2 / 2, K_port * rc * uc ** 2 / 2

    depth = 2 * n * (b + tp) + tp
    env = (W + 2 * frame) * (Lp + 2 * (dport + frame)) * (depth + 2 * t_end)
    Vmetal = (2 * n + 1) * tp * Phi * W * Lp + 2 * t_end * (W + 2 * frame) * (Lp + 2 * (dport + frame))
    geo = dict(A=Ap * Lp, V_core=W * Lp * depth, envelope=env, V_metal=Vmetal, mass=Vmetal * RHO_316L,
               Dh=Dh, Phi=Phi, min_passage_hot=b, min_passage_cold=b, depth=depth)
    return dict(hot=side, cold=side, Rw=Rw, P_h=Ap, P_c=Ap, dp_minor=dp_minor, geo=geo)

# ----------------------------------------------------------------------------------- flat-plate minichannels
def flat_plates(n, W, Lp, b=2e-3, tp=0.4e-3, dport=16e-3, kw=K_316L, K_port=1.5, frame=0.015, t_end=3e-3):
    """Smooth parallel-plate counterflow channels (reference: the laminar j/f optimum)."""
    Dh = 2 * b
    Ap = (2 * n - 1) * W

    def side(T, m):
        rho, cp, k, mu, Pr = props(T)
        u = m / (rho * n * b * W)
        Re = rho * u * Dh / mu
        lam = lambda R: nu_plates_lam(R, Pr, Dh, Lp)
        f, Nu = (96 / Re, lam(Re)) if Re < 2300 else blend(Re, Pr, lam)
        h = Nu * k / Dh
        return dict(hP=h * Ap, dpdx=f / Dh * rho * u ** 2 / 2, Re=Re, h=h, u=u, Nu=Nu)

    Rw = tp / (kw * Ap)
    Aport = PI * dport ** 2 / 4

    def dp_minor(r):
        rh, rc = props(DUTY["Thi"])[0], props(DUTY["Tci"])[0]
        uh, uc = DUTY["Vh"] / 6e4 / Aport, DUTY["Vc"] / 6e4 / Aport
        return K_port * rh * uh ** 2 / 2, K_port * rc * uc ** 2 / 2

    depth = 2 * n * (b + tp) + tp
    env = (W + 2 * frame) * (Lp + 2 * (dport + frame)) * (depth + 2 * t_end)
    Vmetal = (2 * n + 1) * tp * W * Lp + 2 * t_end * (W + 2 * frame) * (Lp + 2 * (dport + frame))
    geo = dict(A=Ap * Lp, V_core=W * Lp * depth, envelope=env, V_metal=Vmetal, mass=Vmetal * RHO_316L, Dh=Dh,
               min_passage_hot=b, min_passage_cold=b, depth=depth)
    return dict(hot=side, cold=side, Rw=Rw, P_h=Ap, P_c=Ap, dp_minor=dp_minor, geo=geo)
