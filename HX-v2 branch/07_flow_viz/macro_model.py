"""Cartridge-scale model of HX-v2 on an axisymmetric (r, z) grid.

1. Distribution: each stream is treated as Darcy flow through its own labyrinth (isotropic permeability, cubic
   symmetry of the gyroid) and as near-free flow in the open plenums/ports (conductance x1000).
   Hot (wastewater): top port -> top cone plenum -> lattice end face (labyrinth A) -> bottom cone -> bottom port.
       Side skins in the header zones (r > R - t_seal) close labyrinth A at the rim.
   Cold (clean water): bottom ring manifold -> shell window (r = R, bottom header) -> labyrinth B -> top window.
       End skins (1 mm) close labyrinth B at both lattice faces. The ring is taken as a uniform-pressure manifold.
2. Temperatures: two-temperature (hot/cold) upwind finite-volume model with a volumetric UA in the 280 mm core
   (as in hx_sim.py, headers adiabatic), UA_v calibrated so that the heat duty equals hx_sim's design basis.

Frame and units follow the Fusion model: mm, z = 0 at the bottom of the hot-outlet spigot.
"""
import json
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq

# geometry (mm)
R, TS, TSEAL, WR, RP = 37.5, 1.5, 1.0, 8.0, 7.5
L_PORT, L_PLEN, L_HDR, L_CORE = 15.0, 22.5, 18.75, 280.0
Z_LAT0 = L_PORT + L_PLEN                  # 37.5
Z_H1 = Z_LAT0 + L_HDR                     # 56.25
Z_H2 = Z_H1 + L_CORE                      # 336.25
Z_LAT1 = Z_H2 + L_HDR                     # 355
Z_TOP = Z_LAT1 + L_PLEN + L_PORT          # 392.5
WIN_BOT = (Z_LAT0 + TS, Z_H1)             # shell window, bottom ring (cold in)
WIN_TOP = (Z_H2, Z_LAT1 - TS)             # shell window, top ring (cold out)

# duty (design basis, hx_sim / final_results.json)
Q_HOT = 4.0 / 60000                       # m3/s
Q_COLD = 3.0 / 60000
T_HIN, T_CIN = 60.0, 20.0
Q_TARGET = 7716.914607657998              # W
TH_OUT_SIM, TC_OUT_SIM = 31.841250620732925, 56.981954803056766
C_H = Q_TARGET / (T_HIN - TH_OUT_SIM)     # W/K  (274.1)
C_C = Q_TARGET / (TC_OUT_SIM - T_CIN)     # W/K  (208.7)
H_H, H_C = 3342.807412710288, 4784.349425703312     # W/m2K (design basis)
SVA, SVB = 552.249488444697, 495.04456970330745     # wetted area density, 1/m
K_W, T_WALL = 16.0, 0.6285934116935218e-3           # 316L, mean wall

H = 0.5                                   # grid step, mm
SIG_OPEN = 1000.0


def grid():
    nr = int(round(R / H))
    nz = int(round(Z_TOP / H))
    rc = (np.arange(nr) + 0.5) * H
    zc = (np.arange(nz) + 0.5) * H
    return nr, nz, rc, zc


def hot_sigma(rc, zc):
    Rr, Zz = np.meshgrid(rc, zc, indexing="ij")
    s = np.zeros_like(Rr)
    port = ((Zz < L_PORT) | (Zz > Z_TOP - L_PORT)) & (Rr < RP)
    rin_b = RP + (R - RP) * (Zz - L_PORT) / L_PLEN
    cone_b = (Zz >= L_PORT) & (Zz < Z_LAT0) & (Rr < rin_b)
    rin_t = R - (R - RP) * (Zz - Z_LAT1) / L_PLEN
    cone_t = (Zz > Z_LAT1) & (Zz <= Z_TOP - L_PORT) & (Rr < rin_t)
    lat = (Zz >= Z_LAT0) & (Zz <= Z_LAT1)
    hdr = lat & ((Zz < Z_H1) | (Zz > Z_H2))
    s[port | cone_b | cone_t] = SIG_OPEN
    s[lat] = 1.0
    s[hdr & (Rr > R - TSEAL)] = 0.0
    return s


def cold_sigma(rc, zc):
    Rr, Zz = np.meshgrid(rc, zc, indexing="ij")
    s = np.zeros_like(Rr)
    lat = (Zz >= Z_LAT0 + TSEAL) & (Zz <= Z_LAT1 - TSEAL)
    s[lat] = 1.0
    return s


def harm(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where((a > 0) & (b > 0), 2 * a * b / (a + b), 0.0)


def darcy(sig, rc, zc, dirichlet):
    """Solve div(sig grad p) = 0 (axisymmetric, per radian). dirichlet: list of (kind, mask_cells, value) where
    kind 'zmax'/'zmin' = axial boundary face of those cells, 'rmax' = outer radial face.
    Returns p, face fluxes Fr (nr+1, nz) and Fz (nr, nz+1), positive along +r/+z, per radian, in grid units."""
    nr, nz = sig.shape
    idx = -np.ones(sig.shape, dtype=np.int64)
    act = sig > 0
    idx[act] = np.arange(act.sum())
    N = act.sum()
    # face conductances
    rf = np.arange(nr + 1) * H
    Gr = np.zeros((nr + 1, nz))
    Gr[1:nr] = harm(sig[:-1], sig[1:]) * rf[1:nr, None]           # area r_f*H / distance H
    Gz = np.zeros((nr, nz + 1))
    Gz[:, 1:nz] = harm(sig[:, :-1], sig[:, 1:]) * rc[:, None]     # area r_c*H / distance H
    rows, cols, vals = [], [], []
    b = np.zeros(N)
    diag = np.zeros(N)
    I, J = np.nonzero(act)
    P = idx[I, J]
    # radial neighbours
    for di, G in ((1, Gr[I + 1, J]), (-1, Gr[I, J])):
        ii = I + di
        ok = (ii >= 0) & (ii < nr) & (G > 0)
        nb = idx[np.clip(ii, 0, nr - 1), J]
        ok &= nb >= 0
        rows += [P[ok]]; cols += [nb[ok]]; vals += [-G[ok]]
        diag[P[ok]] += G[ok]
    for dj, G in ((1, Gz[I, J + 1]), (-1, Gz[I, J])):
        jj = J + dj
        ok = (jj >= 0) & (jj < nz) & (G > 0)
        nb = idx[I, np.clip(jj, 0, nz - 1)]
        ok &= nb >= 0
        rows += [P[ok]]; cols += [nb[ok]]; vals += [-G[ok]]
        diag[P[ok]] += G[ok]
    bc_faces = []
    for kind, m, val in dirichlet:
        Ii, Jj = np.nonzero(m & act)
        if kind in ("zmax", "zmin"):
            G = 2 * sig[Ii, Jj] * rc[Ii]
        else:  # rmax
            G = 2 * sig[Ii, Jj] * (Ii + 1) * H
        diag[idx[Ii, Jj]] += G
        np.add.at(b, idx[Ii, Jj], G * val)
        bc_faces.append((kind, Ii, Jj, G, val))
    A = sp.csr_matrix((np.concatenate(vals + [diag]), (np.concatenate(rows + [np.arange(N)]),
                       np.concatenate(cols + [np.arange(N)]))), shape=(N, N))
    x = spla.spsolve(A.tocsc(), b)
    p = np.full(sig.shape, np.nan)
    p[act] = x
    pz = np.nan_to_num(p)
    Fr = np.zeros((nr + 1, nz))
    Fr[1:nr] = -Gr[1:nr] * (pz[1:] - pz[:-1])
    Fz = np.zeros((nr, nz + 1))
    Fz[:, 1:nz] = -Gz[:, 1:nz] * (pz[:, 1:] - pz[:, :-1])
    for kind, Ii, Jj, G, val in bc_faces:          # boundary fluxes (positive along +r/+z)
        if kind == "zmax":
            Fz[Ii, Jj + 1] = -G * (val - pz[Ii, Jj])
        elif kind == "zmin":
            Fz[Ii, Jj] = -G * (pz[Ii, Jj] - val)
        else:
            Fr[Ii + 1, Jj] = -G * (val - pz[Ii, Jj])
    return p, Fr, Fz


def velocities(Fr, Fz, rc, Qtarget, zref):
    """Scale fluxes to the volumetric flow and return superficial velocity (m/s) at cell centres + scaled fluxes."""
    nr, nz = Fz.shape[0], Fr.shape[1]
    j = int(zref / H)
    Qlu = abs(Fz[:, j].sum()) * 2 * np.pi                       # grid units: (mm^2 per radian) * 2pi
    s = Qtarget / Qlu                                          # m3/s per grid flux unit
    Frs, Fzs = Fr * s, Fz * s                                  # m3/s per radian
    rf = np.arange(nr + 1) * H * 1e-3
    hm = H * 1e-3
    with np.errstate(divide="ignore", invalid="ignore"):
        Ur_f = np.where(rf[:, None] > 0, Frs / (rf[:, None] * hm), 0.0)
    Uz_f = Fzs / (rc[:, None] * 1e-3 * hm)
    Ur = 0.5 * (Ur_f[:-1] + Ur_f[1:])
    Uz = 0.5 * (Uz_f[:, :-1] + Uz_f[:, 1:])
    return Ur, Uz, Frs, Fzs


def temperatures(sh, sc, Frh, Fzh, Frc, Fzc, rc, zc, UAv, bc_hot, bc_cold):
    """Coupled upwind energy balance. Fluxes in m3/s per radian. Returns T_h, T_c (nan outside), Q (W)."""
    nr, nz = sh.shape
    ch, cc = C_H / Q_HOT, C_C / Q_COLD                          # W/K per (m3/s)
    acth, actc = sh > 0, sc > 0
    ih = -np.ones(sh.shape, np.int64); ih[acth] = np.arange(acth.sum())
    ic = -np.ones(sc.shape, np.int64); ic[actc] = np.arange(actc.sum()) + acth.sum()
    N = acth.sum() + actc.sum()
    Rr, Zz = np.meshgrid(rc, zc, indexing="ij")
    core = (Zz >= Z_H1) & (Zz <= Z_H2) & acth & actc
    Vc = Rr * 1e-3 * (H * 1e-3) ** 2                           # m3 per radian
    rows, cols, vals = [], [], []
    b = np.zeros(N)

    def add_fluid(act, ind, Fr, Fz, c):
        I, J = np.nonzero(act)
        P = ind[I, J]
        diag = np.zeros(N)
        # outflow from P through each face; inflow from neighbour
        faces = (("r+", Fr[I + 1, J], I + 1, J), ("r-", -Fr[I, J], I - 1, J),
                 ("z+", Fz[I, J + 1], I, J + 1), ("z-", -Fz[I, J], I, J - 1))
        for name, Fout, ii, jj in faces:       # Fout > 0: leaving P
            out = Fout > 0
            np.add.at(diag, P[out], c * Fout[out])
            inn = Fout < 0
            okn = inn & (ii >= 0) & (ii < nr) & (jj >= 0) & (jj < nz)
            nb = ind[np.clip(ii, 0, nr - 1), np.clip(jj, 0, nz - 1)]
            okn &= nb >= 0
            rows.append(P[okn]); cols.append(nb[okn]); vals.append(c * Fout[okn])   # -c|F| T_nb
        return diag

    dh = add_fluid(acth, ih, Frh, Fzh, ch)
    dc = add_fluid(actc, ic, Frc, Fzc, cc)
    diag = dh + dc
    # coupling
    I, J = np.nonzero(core)
    g = UAv * Vc[I, J]
    diag[ih[I, J]] += g; rows.append(ih[I, J]); cols.append(ic[I, J]); vals.append(-g)
    diag[ic[I, J]] += g; rows.append(ic[I, J]); cols.append(ih[I, J]); vals.append(-g)
    # inflow boundary conditions
    for (Ii, Jj, Fin, T, c, ind) in (bc_hot + (ch, ih), bc_cold + (cc, ic)):
        np.add.at(b, ind[Ii, Jj], c * Fin * T)
    A = sp.csr_matrix((np.concatenate(vals + [diag]), (np.concatenate(rows + [np.arange(N)]),
                       np.concatenate(cols + [np.arange(N)]))), shape=(N, N))
    x = spla.spsolve(A.tocsc(), b)
    Th = np.full(sh.shape, np.nan); Th[acth] = x[ih[acth]]
    Tc = np.full(sc.shape, np.nan); Tc[actc] = x[ic[actc]]
    Q = float((g * (x[ih[I, J]] - x[ic[I, J]])).sum() * 2 * np.pi)
    return Th, Tc, Q


def main(out="macro_fields.npz"):
    nr, nz, rc, zc = grid()
    Rr, Zz = np.meshgrid(rc, zc, indexing="ij")
    # ---- hot distribution
    sh = hot_sigma(rc, zc)
    top = np.zeros(sh.shape, bool); top[:, -1] = True
    bot = np.zeros(sh.shape, bool); bot[:, 0] = True
    ph, Frh_, Fzh_ = darcy(sh, rc, zc, [("zmax", top, 1.0), ("zmin", bot, 0.0)])
    Urh, Uzh, Frh, Fzh = velocities(Frh_, Fzh_, rc, Q_HOT, 200.0)
    # ---- cold distribution
    sc = cold_sigma(rc, zc)
    edge = np.zeros(sc.shape, bool); edge[-1, :] = True
    winb = edge & (Zz > WIN_BOT[0]) & (Zz < WIN_BOT[1])
    wint = edge & (Zz > WIN_TOP[0]) & (Zz < WIN_TOP[1])
    pc, Frc_, Fzc_ = darcy(sc, rc, zc, [("rmax", winb, 1.0), ("rmax", wint, 0.0)])
    Urc, Uzc, Frc, Fzc = velocities(Frc_, Fzc_, rc, Q_COLD, 200.0)
    # inflow faces for the energy equation (m3/s per radian, positive = entering the domain)
    Ii, Jj = np.nonzero(top & (sh > 0)); bc_hot = (Ii, Jj, -Fzh[Ii, Jj + 1], T_HIN)
    Ii, Jj = np.nonzero(winb & (sc > 0)); bc_cold = (Ii, Jj, -Frc[Ii + 1, Jj], T_CIN)
    print("hot inflow check  %.4e m3/s" % (bc_hot[2].sum() * 2 * np.pi), "target", Q_HOT)
    print("cold inflow check %.4e m3/s" % (bc_cold[2].sum() * 2 * np.pi), "target", Q_COLD)
    # ---- temperatures, UA_v calibrated to the hx_sim duty
    V_core = np.pi * (R * 1e-3) ** 2 * L_CORE * 1e-3
    UAv0 = 1195.222635672489 / V_core

    def dQ(UAv):
        return temperatures(sh, sc, Frh, Fzh, Frc, Fzc, rc, zc, UAv, bc_hot, bc_cold)[2] - Q_TARGET
    UAv = brentq(dQ, 0.5 * UAv0, 3 * UAv0, xtol=1e-3 * UAv0)
    Th, Tc, Q = temperatures(sh, sc, Frh, Fzh, Frc, Fzc, rc, zc, UAv, bc_hot, bc_cold)
    # mixed outlet temperatures
    Ii, Jj = np.nonzero(bot & (sh > 0)); w = -Fzh[Ii, Jj]
    Th_out = float((Th[Ii, Jj] * w).sum() / w.sum())
    Ii, Jj = np.nonzero(wint & (sc > 0)); w = Frc[Ii + 1, Jj]
    Tc_out = float((Tc[Ii, Jj] * w).sum() / w.sum())
    # wall (mid-thickness) temperature from the local resistances
    Rh = 1 / (H_H * SVA); Rc = 1 / (H_C * SVB)
    Rw = T_WALL / (K_W * 0.5 * (SVA + SVB))
    frac = (Rh + 0.5 * Rw) / (Rh + Rw + Rc)
    Tw = Th - frac * (Th - Tc)
    # cold-side flow uniformity at the start/end of the core
    res = dict(UA_v=UAv, UA_eff=UAv * V_core, UA_sim=1195.222635672489, Q=Q, Th_out=Th_out, Tc_out=Tc_out,
               Th_out_sim=TH_OUT_SIM, Tc_out_sim=TC_OUT_SIM, wall_frac=frac,
               U_hot_mean=Q_HOT / (np.pi * (R * 1e-3) ** 2), U_cold_mean=Q_COLD / (np.pi * (R * 1e-3) ** 2))
    for zq in (Z_H1 + 2, Z_H1 + 20, Z_H1 + 40, 200.0, Z_H2 - 2):
        j = int(zq / H)
        u = Uzc[:, j]
        res[f"cold_Uz_max_over_mean_z{zq:.0f}"] = float(u.max() / ((u * rc).sum() / rc.sum()))
    print(json.dumps(res, indent=1))
    np.savez_compressed(out, rc=rc, zc=zc, H=H, sh=sh, sc=sc, Urh=Urh, Uzh=Uzh, Urc=Urc, Uzc=Uzc,
                        Th=Th, Tc=Tc, Tw=Tw, ph=ph, pc=pc,
                        win_bot_flux=np.where(winb & (sc > 0), Frc[1:, :], 0).sum(0),
                        win_top_flux=np.where(wint & (sc > 0), Frc[1:, :], 0).sum(0))
    json.dump(res, open(out.replace(".npz", ".json"), "w"), indent=1)


if __name__ == "__main__":
    main()
