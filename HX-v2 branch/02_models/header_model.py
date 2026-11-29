"""Cold-side ring header of the TPMS cartridge: 2-D axisymmetric Darcy-Forchheimer flow in the lattice.

The cold labyrinth is treated as an isotropic porous medium whose pressure gradient follows the CFD friction
law of the labyrinth:  |grad p| = f(Re) / Dh * rho * u^2 / 2,  u = interstitial speed = |u_D| / phi.
Domain (r, z): 0 <= r <= R, 0 <= z <= Z. Header zone 0 <= z <= Lh is fed from the ring at r = R (uniform
pressure p_ring); the end face z = 0 is sealed; r = R is a wall for z > Lh; outlet at z = Z with uniform
pressure (core far field, Z >= Lh + 1.5 R). Picard iteration on the effective permeability.
Outputs: header pressure drop (p_ring - p at the start of the uniform core), axial-velocity non-uniformity
along z, and the fraction of flow entering the core within +-5 % of the mean.
"""
import numpy as np
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import spsolve

def solve_header(R, Lh, Q, phi, Dh, rho, mu, f_of_Re, nr=40, nz=None, Zfac=2.0, iters=40):
    Z = Lh + Zfac * R
    if nz is None:
        nz = int(nr * Z / R)
    dr, dz = R / nr, Z / nz
    rc = (np.arange(nr) + 0.5) * dr
    zc = (np.arange(nz) + 0.5) * dz
    N = nr * nz
    idx = lambda i, j: j * nr + i
    # start with Darcy coefficient from a guess speed
    uD_mean = Q / (np.pi * R ** 2)
    Kc = np.full((nz, nr), 1.0)           # conductance k = uD / |grad p|  [m^2/(Pa s)]
    def conductance(uD):
        u = np.maximum(np.abs(uD) / phi, 1e-6)
        Re = rho * u * Dh / mu
        gp = f_of_Re(Re) / Dh * rho * u ** 2 / 2
        return np.abs(uD) / gp
    Kc[:] = conductance(uD_mean)
    p_out = 0.0
    for it in range(iters):
        A = lil_matrix((N, N)); b = np.zeros(N)
        for j in range(nz):
            for i in range(nr):
                n = idx(i, j); diag = 0.0
                # radial faces (area 2 pi r dz)
                if i < nr - 1:
                    kf = 2 / (1 / Kc[j, i] + 1 / Kc[j, i + 1]); rf = rc[i] + dr / 2
                    c = kf * 2 * np.pi * rf * dz / dr
                    A[n, idx(i + 1, j)] -= c; diag += c
                else:
                    if zc[j] <= Lh:          # open to ring (Dirichlet p_ring = P0 unknown -> set P0 = 1, scale later)
                        c = Kc[j, i] * 2 * np.pi * R * dz / (dr / 2)
                        diag += c; b[n] += c * 1.0
                if i > 0:
                    kf = 2 / (1 / Kc[j, i] + 1 / Kc[j, i - 1]); rf = rc[i] - dr / 2
                    c = kf * 2 * np.pi * rf * dz / dr
                    A[n, idx(i - 1, j)] -= c; diag += c
                # axial faces (area 2 pi r dr)
                area = 2 * np.pi * rc[i] * dr
                if j < nz - 1:
                    kf = 2 / (1 / Kc[j, i] + 1 / Kc[j + 1, i])
                    c = kf * area / dz
                    A[n, idx(i, j + 1)] -= c; diag += c
                else:                         # outlet p = 0
                    c = Kc[j, i] * area / (dz / 2)
                    diag += c
                if j > 0:
                    kf = 2 / (1 / Kc[j, i] + 1 / Kc[j - 1, i])
                    c = kf * area / dz
                    A[n, idx(i, j - 1)] -= c; diag += c
                A[n, n] += diag
        p1 = spsolve(csr_matrix(A), b).reshape(nz, nr)   # solution for p_ring = 1 Pa with current K
        # flow for p_ring = 1
        q1 = np.sum(Kc[-1, :] * (p1[-1, :] - 0) / (dz / 2) * 2 * np.pi * rc * dr)
        scale = Q / q1                                       # linear in p for fixed K
        p = p1 * scale
        # velocities (superficial) at cell centres
        gz = np.gradient(p, dz, axis=0); gr = np.gradient(p, dr, axis=1)
        uz, ur = -Kc * gz, -Kc * gr
        uD = np.hypot(uz, ur)
        Knew = conductance(np.maximum(uD, 1e-3 * uD_mean))
        if np.max(np.abs(Knew / Kc - 1)) < 1e-4:
            Kc = Knew; break
        Kc = 0.5 * Kc + 0.5 * Knew
    # axial-velocity profiles
    prof = {}
    for zq in (Lh, Lh + 0.25 * R, Lh + 0.5 * R, Lh + R):
        jq = min(int(zq / dz), nz - 1)
        w = uz[jq, :]
        wm = np.sum(w * rc) / np.sum(rc)
        prof[f"{(zq - Lh) / R:.2f}R"] = dict(cov=float(np.sqrt(np.sum((w - wm) ** 2 * rc) / np.sum(rc)) / wm),
                                             umin_over_mean=float(w.min() / wm), umax_over_mean=float(w.max() / wm))
    # header pressure drop: ring pressure minus (core pressure extrapolated back to z = Lh along the uniform gradient)
    jo = nz - 1
    g_core = -np.mean(gz[int((Lh + R) / dz):, :])
    p_core_at_Lh = np.mean(p[jo, :]) + g_core * (zc[jo] - Lh)
    dp_hdr = scale * 1.0 - p_core_at_Lh
    return dict(dp_header=float(dp_hdr), p_ring=float(scale), grad_core=float(g_core), profiles=prof,
                p=p, uz=uz, ur=ur, rc=rc, zc=zc, iters=it + 1)
