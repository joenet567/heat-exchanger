"""Particle paths through HX-v2, inlet port to outlet port, for the flow viewer.

Velocity inside the lattice = sum_i U_i(r,z) * W_i(x mod a)   (two-scale / homogenised Stokes flow)
  U = cartridge-scale superficial velocity from macro_model.py, W_i = unit-cell Stokes fields (unitcell_stokes.py).
Velocity in the cone plenums/ports (hot) = macro potential-like Darcy field with open-region conductance.
Ring manifolds and side ports (cold) = kinematic manifold model: uniform drain around the ring, so the azimuthal
  speed falls linearly from the port to the far side; the drain angle of each particle is uniform on (-pi, pi).
Particles are kept inside their own labyrinth by projecting along grad F if they come within ~0.1 mm of a wall.
"""
import json, time
import numpy as np
from macro_model import (R, TS, TSEAL, WR, RP, Z_LAT0, Z_H1, Z_H2, Z_LAT1, Z_TOP, WIN_BOT, WIN_TOP, H,
                         Q_HOT, Q_COLD, L_PORT)

A_MM = 5.5
K = 2 * np.pi / A_MM
CA, CB = 0.30941653783385165, -0.7661821892289471
X_PORT_END = R + WR + TS + L_PORT          # 62 mm
ZC_IN, ZC_OUT = 0.5 * (Z_LAT0 + Z_H1), 0.5 * (Z_H2 + Z_LAT1)   # 46.875, 345.625
STUB = 30.0                                # visual inlet/outlet pipe stub length (mm)
V_PORT_H = Q_HOT / (np.pi * (RP * 1e-3) ** 2)     # m/s
V_PORT_C = Q_COLD / (np.pi * (RP * 1e-3) ** 2)
A_RING = WR * (Z_H1 - Z_LAT0) * 1e-6             # m2 ring cross-section
V_RING0 = 0.5 * Q_COLD / A_RING                  # m/s at the port, each way
R_RING_IN = R + WR - 1.5                          # where port flow enters the ring

rng = np.random.default_rng(7)

# ------------------------------------------------------------------ fields
uc = np.load("unitcell_fields.npz")
NC = int(uc["n"])
WG = {k: np.ascontiguousarray(np.moveaxis(uc[k].reshape(9, NC, NC, NC), 0, -1)) for k in ("A", "B")}
mf = np.load("macro_fields.npz")
RC, ZC = mf["rc"], mf["zc"]
NR, NZ = len(RC), len(ZC)
MAC = {"hot": (mf["Urh"], mf["Uzh"]), "cold": (mf["Urc"], mf["Uzc"])}
def _fill(a):
    from scipy import ndimage
    bad = ~np.isfinite(a)
    _, (ii, jj) = ndimage.distance_transform_edt(bad, return_indices=True)
    return a[ii, jj]


TF = {"hot": _fill(mf["Th"]), "cold": _fill(mf["Tc"])}


def bilin(field, r, z):
    fr = np.clip(r / H - 0.5, 0, NR - 1.0001)
    fz = np.clip(z / H - 0.5, 0, NZ - 1.0001)
    i, j = fr.astype(int), fz.astype(int)
    a, b = fr - i, fz - j
    f = np.nan_to_num(field)
    return ((1 - a) * (1 - b) * f[i, j] + a * (1 - b) * f[i + 1, j] + (1 - a) * b * f[i, j + 1] + a * b * f[i + 1, j + 1])


def macro_U(fluid, p):
    r = np.hypot(p[:, 0], p[:, 1])
    Ur = bilin(MAC[fluid][0], r, p[:, 2]); Uz = bilin(MAC[fluid][1], r, p[:, 2])
    with np.errstate(invalid="ignore", divide="ignore"):
        c = np.where(r > 1e-9, p[:, 0] / r, 0.0); s = np.where(r > 1e-9, p[:, 1] / r, 0.0)
    return np.stack([Ur * c, Ur * s, Uz], 1)          # m/s superficial


def micro(lab, U, p):
    """local velocity (m/s) in labyrinth lab at points p (mm, Fusion frame) for superficial macro velocity U."""
    q = np.stack([p[:, 0], p[:, 1], p[:, 2] - Z_LAT0], 1)
    s = q / A_MM * NC - 0.5
    f0 = np.floor(s)
    fr = s - f0
    i0 = f0.astype(int) % NC
    i1 = (i0 + 1) % NC
    Wg = WG[lab]
    acc = np.zeros((len(p), 9))
    for cx in (0, 1):
        wx = fr[:, 0] if cx else 1 - fr[:, 0]
        ix = i1[:, 0] if cx else i0[:, 0]
        for cy in (0, 1):
            wy = fr[:, 1] if cy else 1 - fr[:, 1]
            iy = i1[:, 1] if cy else i0[:, 1]
            for cz in (0, 1):
                wz = fr[:, 2] if cz else 1 - fr[:, 2]
                iz = i1[:, 2] if cz else i0[:, 2]
                acc += (wx * wy * wz)[:, None] * Wg[ix, iy, iz]
    acc = acc.reshape(-1, 3, 3)                       # [forcing i, component c]
    return np.einsum("ni,nic->nc", U, acc)


def F_grad(p):
    x, y, z = K * p[:, 0], K * p[:, 1], K * (p[:, 2] - Z_LAT0)
    sx, cx, sy, cy, sz, cz = np.sin(x), np.cos(x), np.sin(y), np.cos(y), np.sin(z), np.cos(z)
    F = sx * cy + sy * cz + sz * cx
    g = K * np.stack([cx * cy - sz * sx, -sx * sy + cy * cz, -sy * sz + cz * cx], 1)
    return F, g


def keep_in(lab, p, margin=0.10, iters=6):
    """project points into labyrinth lab, at least ~margin mm from the analytic wall."""
    for _ in range(iters):
        F, g = F_grad(p)
        gg = (g * g).sum(1) + 1e-12
        dF = margin * np.sqrt(gg)
        if lab == "A":
            need = F < CA + dF
            step = (CA + dF - F)
        else:
            need = F > CB - dF
            step = (CB - dF - F)
        if not need.any():
            break
        dp = (step[need] / gg[need])[:, None] * g[need]
        L = np.linalg.norm(dp, axis=1, keepdims=True)
        p[need] += dp * np.minimum(1.0, 0.5 / np.maximum(L, 1e-12))      # at most 0.5 mm per pass (|grad F| can be small)
    return p


def flux_snap(lab, fluid, p, normal, tangents, radius, M=96):
    """re-seat each particle at a flux-weighted point of its own labyrinth close to where it arrives, so the
    micro-scale position across the channel is sampled by flow rate (otherwise snapped particles sit near walls)."""
    N = len(p)
    out = p.copy()
    a = rng.uniform(-1, 1, (N, M)); b = rng.uniform(-1, 1, (N, M))
    cand = p[:, None, :] + radius * (a[..., None] * tangents[0][:, None, :] + b[..., None] * tangents[1][:, None, :])
    c = cand.reshape(-1, 3)
    F, g = F_grad(c)
    G = np.linalg.norm(g, axis=1)
    inside = (F > CA + 0.1 * G) if lab == "A" else (F < CB - 0.1 * G)
    U = macro_U(fluid, np.column_stack([c[:, :2], np.clip(c[:, 2], Z_LAT0 + 1.3, Z_LAT1 - 1.3)]))
    if fluid == "hot":
        U = np.repeat(macro_U(fluid, np.column_stack([p[:, :2], np.full(N, 0.5 * (Z_LAT0 + Z_LAT1))])), M, 0)
    v = micro(lab, U, c)
    nrm = np.repeat(normal, M, 0)
    w = np.where(inside, np.maximum((v * nrm).sum(1), 0), 0).reshape(N, M)
    for k in range(N):
        if w[k].sum() > 0:
            j = rng.choice(M, p=w[k] / w[k].sum())
            out[k] = cand[k, j]
    return out


def T_at(fluid, p):
    r = np.hypot(p[:, 0], p[:, 1])
    return bilin(TF[fluid], np.minimum(r, R - 0.3), np.clip(p[:, 2], Z_LAT0 + 1.2, Z_LAT1 - 1.2))


def slip_radial(v, x, r, lim):
    """near a cylindrical wall at radius lim: drop the outward radial component (particle slides along it)."""
    near = r > lim - 0.1
    if near.any():
        nx, ny = x[near, 0] / r[near], x[near, 1] / r[near]
        vr = v[near, 0] * nx + v[near, 1] * ny
        vr = np.maximum(vr, 0)
        v[near, 0] -= vr * nx; v[near, 1] -= vr * ny
    return v


def unstick(x, lim, lab):
    """a channel pocket cut by the shell can trap a particle between the radial clamp and the wall projection:
    move such particles 0.5 mm towards the axis and re-project into their labyrinth."""
    r = np.hypot(x[:, 0], x[:, 1]) + 1e-9
    out = r > lim + 0.01
    if out.any():
        s = (r[out] - 0.5) / r[out]
        x[out, 0] *= s; x[out, 1] *= s
        x[out] = keep_in(lab, x[out])
    return x


# ------------------------------------------------------------------ generic integrator
def integrate(p, vel_fn, done_fn, fix_fn, ds, dt_max=0.02, t_max=90.0, max_steps=60000, rec=4, kick_fn=None, chk=150):
    """RK4 with step length ~ds (mm). vel_fn(p) -> mm/s. Returns list of (N_i, 4) arrays [x, y, z, t], end times."""
    N = len(p)
    t = np.zeros(N)
    active = np.ones(N, bool)
    RI, RP_, RT = [np.arange(N)], [p.copy()], [np.zeros(N)]
    chk_pos = p.copy()
    kicks = np.zeros(N, int)
    for it in range(1, max_steps + 1):
        idx = np.nonzero(active)[0]
        if len(idx) == 0:
            break
        x = p[idx]
        v1 = vel_fn(x, idx)
        sp = np.linalg.norm(v1, axis=1)
        dt = np.minimum(ds / np.maximum(sp, 1e-9), dt_max)[:, None]
        v2 = vel_fn(x + 0.5 * dt * v1, idx)
        v3 = vel_fn(x + 0.5 * dt * v2, idx)
        v4 = vel_fn(x + dt * v3, idx)
        xn = x + dt / 6 * (v1 + 2 * v2 + 2 * v3 + v4)
        xn = fix_fn(xn, idx)
        p[idx] = xn
        t[idx] += dt[:, 0]
        if kick_fn is not None and it % chk == 0:
            disp = np.linalg.norm(p[idx] - chk_pos[idx], axis=1)
            st = disp < 0.25 * ds / 0.06
            if st.any():
                xs = p[idx[st]].copy()
                p[idx[st]] = kick_fn(xs)
                xn = p[idx]
                kicks[idx[st]] += 1
            chk_pos[idx] = p[idx]
        fin = done_fn(xn, idx) | (t[idx] > t_max)
        keep = fin | (it % rec == 0)
        RI.append(idx[keep]); RP_.append(xn[keep]); RT.append(t[idx][keep])
        active[idx[fin]] = False
    t[active] = np.inf                     # still running at max_steps: treat as failed
    I = np.concatenate(RI); Pp = np.concatenate(RP_); T = np.concatenate(RT)
    o = np.argsort(I, kind="stable")
    I, Pp, T = I[o], Pp[o], T[o]
    cuts = np.searchsorted(I, np.arange(1, N))
    if kick_fn is not None:
        print(f"    stalled-particle kicks: {kicks.sum()} on {np.count_nonzero(kicks)} of {N} particles", flush=True)
    return [np.column_stack([a, b]) for a, b in zip(np.split(Pp, cuts), np.split(T, cuts))], t


# ------------------------------------------------------------------ hot stream
def trace_hot(N):
    r = 7.0 * np.sqrt(rng.random(N)); th = rng.random(N) * 2 * np.pi
    p0 = np.stack([r * np.cos(th), r * np.sin(th), np.full(N, Z_TOP)], 1)
    # upstream stub: straight, at port speed
    segs = [[] for _ in range(N)]
    for k in range(N):
        zs = np.linspace(Z_TOP + STUB, Z_TOP, 8)
        tt = (zs[0] - zs) * 1e-3 / V_PORT_H
        segs[k].append(np.column_stack([np.repeat(p0[k:k + 1, :2], 8, 0), zs, tt]))
    # top port + cone (macro field)
    p = p0.copy()

    def vel_open(x, idx):
        v = macro_U("hot", x) * 1e3
        slow = np.linalg.norm(v, axis=1) < 5.0          # corners of the cones: keep particles moving down/in
        if slow.any():
            r = np.hypot(x[slow, 0], x[slow, 1]) + 1e-9
            v[slow, 2] -= 5.0
            v[slow, 0] -= 2.0 * x[slow, 0] / r; v[slow, 1] -= 2.0 * x[slow, 1] / r
        return v

    def fix_open(x, idx):
        r = np.hypot(x[:, 0], x[:, 1])
        z = x[:, 2]
        rin = np.where(z > Z_TOP - L_PORT, RP, R - (R - RP) * (z - Z_LAT1) / (Z_TOP - L_PORT - Z_LAT1))
        rin = np.where(z < Z_LAT0, np.where(z < L_PORT, RP, RP + (R - RP) * (z - L_PORT) / (Z_LAT0 - L_PORT)), rin)
        lim = rin - 0.3
        s = np.where(r > lim, lim / np.maximum(r, 1e-9), 1.0)
        x[:, :2] *= s[:, None]
        return x
    h1, t1 = integrate(p, vel_open, lambda x, idx: x[:, 2] <= Z_LAT1, fix_open, ds=0.4)
    p = np.array([h[-1, :3] for h in h1]); p[:, 2] = Z_LAT1 - 0.15
    N_ = len(p)
    p = flux_snap("A", "hot", p, np.tile([0, 0, -1.0], (N_, 1)),
                  (np.tile([1.0, 0, 0], (N_, 1)), np.tile([0, 1.0, 0], (N_, 1))), radius=2.75)
    r_ = np.hypot(p[:, 0], p[:, 1]); lim_ = R - TSEAL - 0.2
    p[:, :2] *= np.where(r_ > lim_, lim_ / np.maximum(r_, 1e-9), 1.0)[:, None]
    p = keep_in("A", p)

    def kick(x):           # trapped in a channel pocket cut by the shell: move 1.5 mm in and 0.5 mm downstream
        r = np.hypot(x[:, 0], x[:, 1]) + 1e-9
        f = np.maximum(r - 1.5, 0) / r
        x[:, 0] *= f; x[:, 1] *= f; x[:, 2] -= 0.5
        return keep_in("A", x)
    def vel_lat(x, idx):
        r = np.hypot(x[:, 0], x[:, 1]) + 1e-9
        hdr = (x[:, 2] < Z_H1) | (x[:, 2] > Z_H2)
        lim = np.where(hdr, R - TSEAL - 0.15, R - 0.15)
        rl = np.minimum(r, np.where(hdr, R - TSEAL - 0.6, R - 0.6))      # macro lookup away from blocked cells
        xl = np.column_stack([x[:, 0] * rl / r, x[:, 1] * rl / r, np.clip(x[:, 2], Z_LAT0 + 0.3, Z_LAT1 - 0.3)])
        v = micro("A", macro_U("hot", xl), x) * 1e3
        return slip_radial(v, x, r, lim)

    def fix_lat(x, idx):
        r = np.hypot(x[:, 0], x[:, 1])
        hdr = (x[:, 2] < Z_H1) | (x[:, 2] > Z_H2)
        lim = np.where(hdr, R - TSEAL - 0.15, R - 0.15)
        s = np.where(r > lim, lim / np.maximum(r, 1e-9), 1.0)
        x[:, :2] *= s[:, None]
        x[:, 2] = np.minimum(x[:, 2], Z_LAT1 - 0.1)
        inside = x[:, 2] > Z_LAT0
        if inside.any():
            x0 = x[inside].copy()
            x1 = keep_in("A", x0.copy())
            big = np.linalg.norm(x1 - x0, axis=1) > 1.0          # projection would jump: kick inward instead
            if big.any():
                x1[big] = kick(x0[big])
            x[inside] = x1
        return unstick(x, lim, "A")
    h2, t2 = integrate(p, vel_lat, lambda x, idx: x[:, 2] <= Z_LAT0, fix_lat, ds=0.06, kick_fn=kick)
    p = np.array([h[-1, :3] for h in h2]); p[:, 2] = Z_LAT0 - 0.05
    h3, t3 = integrate(p, vel_open, lambda x, idx: x[:, 2] <= 0.0, fix_open, ds=0.4)
    paths = []
    for k in range(N):
        a = segs[k][0]
        T0 = a[-1, 3]
        b = h1[k].copy(); b[:, 3] += T0; T0 = b[-1, 3]
        c = h2[k].copy(); c[:, 3] += T0; T0 = c[-1, 3]
        d = h3[k].copy(); d[:, 3] += T0; T0 = d[-1, 3]
        zs = np.linspace(0, -STUB, 8)
        e = np.column_stack([np.repeat(d[-1:, :2], 8, 0), zs, T0 + (0 - zs) * 1e-3 / V_PORT_H])
        paths.append(np.vstack([a, b[1:], c[1:], d[1:], e[1:]]))
    ok = (t2 < 89.0) & (t1 < 89.0) & (t3 < 89.0)
    return paths, ok


# ------------------------------------------------------------------ cold stream (kinematic manifolds)
def ring_in_path(y0, z0, th_t, z_e):
    """port end -> ring -> window at angle th_t, height z_e. Returns (M, 4) [x,y,z,t]."""
    pts = []
    # stub + port, straight along -x
    xs = np.linspace(X_PORT_END + STUB, R_RING_IN + 1.0, 14)
    t = (xs[0] - xs) * 1e-3 / V_PORT_C
    for x, tt in zip(xs, t):
        pts.append((x, y0, z0, tt))
    T = t[-1]
    # spiral in the ring
    n = max(12, int(abs(th_t) / 0.03))
    s = np.linspace(0, 1, n)
    th = th_t * s
    sm = s * s * (3 - 2 * s)
    r = (R_RING_IN + 1.0) - ((R_RING_IN + 1.0) - (R + 0.4)) * sm ** 1.5
    zz = z0 + (z_e - z0) * sm
    yoff = y0 * (1 - sm)                               # lateral offset of the port fades out
    X = r * np.cos(th) - yoff * np.sin(th); Y = r * np.sin(th) + yoff * np.cos(th)
    prev = np.array([pts[-1][0], pts[-1][1], pts[-1][2]])
    for k in range(1, n):
        cur = np.array([X[k], Y[k], zz[k]])
        v = max(V_RING0 * (1 - abs(th[k]) / np.pi), 0.025)
        v = max(v, V_PORT_C * np.exp(-abs(th[k]) * R / 6.0))   # port jet decays over ~6 mm of arc
        T += np.linalg.norm(cur - prev) * 1e-3 / v
        pts.append((*cur, T)); prev = cur
    return np.array(pts)


def ring_out_path(p_e, t0):
    """window exit point -> ring -> outlet port -> stub."""
    x, y, z = p_e
    th0 = np.arctan2(y, x)
    pts = [(x, y, z, t0)]
    n = max(12, int(abs(th0) / 0.03))
    s = np.linspace(0, 1, n)
    sm = s * s * (3 - 2 * s)
    th = th0 * (1 - s)
    r = (R + 0.4) + ((R_RING_IN + 1.0) - (R + 0.4)) * (1 - (1 - sm) ** 1.5)
    yp = np.clip((abs(th0) / np.pi) * 6.5, 0, 6.5) * np.sign(th0) * 0.7
    zp = np.clip(z, ZC_OUT - 6.5, ZC_OUT + 6.5)
    zz = z + (zp - z) * sm
    yoff = yp * sm
    X = r * np.cos(th) - yoff * np.sin(th); Y = r * np.sin(th) + yoff * np.cos(th)
    T = t0; prev = np.array([x, y, z])
    for k in range(1, n):
        cur = np.array([X[k], Y[k], zz[k]])
        v = max(V_RING0 * (1 - abs(th[k]) / np.pi), 0.025)
        v = max(v, V_PORT_C * np.exp(-abs(th[k]) * R / 6.0))
        T += np.linalg.norm(cur - prev) * 1e-3 / v
        pts.append((*cur, T)); prev = cur
    xs = np.linspace(prev[0], X_PORT_END + STUB, 14)[1:]
    for xx in xs:
        cur = np.array([xx, prev[1], prev[2]])
        T += np.linalg.norm(cur - np.array(pts[-1][:3])) * 1e-3 / V_PORT_C
        pts.append((*cur, T))
    return np.array(pts)


def trace_cold(N):
    # inlet: uniform over the port bore
    rr = 7.0 * np.sqrt(rng.random(N)); a = rng.random(N) * 2 * np.pi
    y0, z0 = rr * np.cos(a), ZC_IN + rr * np.sin(a)
    u = np.minimum(rng.random(N), 0.985)
    th_t = np.where(y0 >= 0, 1, -1) * np.pi * u
    # entry height ~ window flux profile
    wf = mf["win_bot_flux"]; cdf = np.cumsum(wf) / wf.sum()
    z_e = np.interp(rng.random(N), cdf, ZC) + rng.uniform(-0.25, 0.25, N)
    z_e = np.clip(z_e, WIN_BOT[0] + 0.3, WIN_BOT[1] - 0.3)
    pre = [ring_in_path(y0[k], z0[k], th_t[k], z_e[k]) for k in range(N)]
    p = np.array([q[-1, :3] for q in pre])
    rr_ = np.hypot(p[:, 0], p[:, 1]); p[:, :2] *= ((R - 0.25) / rr_)[:, None]
    th_ = np.arctan2(p[:, 1], p[:, 0])
    nin = np.column_stack([-np.cos(th_), -np.sin(th_), np.zeros(len(p))])
    tth = np.column_stack([-np.sin(th_), np.cos(th_), np.zeros(len(p))])
    tz = np.tile([0, 0, 1.0], (len(p), 1))
    p = flux_snap("B", "cold", p, nin, (tth, tz), radius=2.75)
    p[:, 2] = np.clip(p[:, 2], WIN_BOT[0] + 0.2, WIN_BOT[1] - 0.2)
    rr_ = np.hypot(p[:, 0], p[:, 1]); p[:, :2] *= ((R - 0.25) / rr_)[:, None]
    p = keep_in("B", p)

    def kick(x):
        r = np.hypot(x[:, 0], x[:, 1]) + 1e-9
        f = np.maximum(r - 1.5, 0) / r
        x[:, 0] *= np.where(r > R - 2.0, f, 1.0); x[:, 1] *= np.where(r > R - 2.0, f, 1.0)
        x[:, 2] = np.clip(x[:, 2] + 0.5, Z_LAT0 + TSEAL + 0.3, Z_LAT1 - TSEAL - 0.3)
        return keep_in("B", x)
    def vel_lat(x, idx):
        xc = np.column_stack([x[:, :2], np.clip(x[:, 2], Z_LAT0 + 1.3, Z_LAT1 - 1.3)])
        v = micro("B", macro_U("cold", xc), x) * 1e3
        r = np.hypot(x[:, 0], x[:, 1]) + 1e-9
        win = in_win_top(x) | ((x[:, 2] > WIN_BOT[0]) & (x[:, 2] < WIN_BOT[1]))
        v = slip_radial(v, x, r, np.where(win, 1e9, R - 0.15))
        top = x[:, 2] > Z_LAT1 - TSEAL - 0.3
        v[top, 2] = np.minimum(v[top, 2], 0)
        bot = x[:, 2] < Z_LAT0 + TSEAL + 0.3
        v[bot, 2] = np.maximum(v[bot, 2], 0)
        return v

    def in_win_top(x):
        return (x[:, 2] > WIN_TOP[0]) & (x[:, 2] < WIN_TOP[1])

    def fix_lat(x, idx):
        r = np.hypot(x[:, 0], x[:, 1])
        lim = np.where(in_win_top(x) | ((x[:, 2] > WIN_BOT[0]) & (x[:, 2] < WIN_BOT[1])), R - 0.05, R - 0.15)
        s = np.where(r > lim, lim / np.maximum(r, 1e-9), 1.0)
        x[:, :2] *= s[:, None]
        x[:, 2] = np.clip(x[:, 2], Z_LAT0 + TSEAL + 0.12, Z_LAT1 - TSEAL - 0.12)
        x0 = x.copy()
        x = keep_in("B", x)
        big = np.linalg.norm(x - x0, axis=1) > 1.0
        if big.any():
            x[big] = kick(x0[big])
        return unstick(x, lim, "B")

    def done(x, idx):
        return in_win_top(x) & (np.hypot(x[:, 0], x[:, 1]) > R - 0.35)
    h, tl = integrate(p, vel_lat, done, fix_lat, ds=0.06, kick_fn=kick)
    paths = []
    for k in range(N):
        a = pre[k]
        b = h[k].copy(); b[:, 3] += a[-1, 3]
        c = ring_out_path(b[-1, :3], b[-1, 3])
        paths.append(np.vstack([a, b[1:], c[1:]]))
    ok = tl < 89.0
    return paths, ok


# ------------------------------------------------------------------ resampling / packing
def resample(path, dt):
    t = path[:, 3]
    tt = np.arange(0, t[-1], dt)
    return np.column_stack([np.interp(tt, t, path[:, i]) for i in range(3)])


def main(N_hot=660, N_cold=640, dt=0.02):
    t0 = time.time()
    hot, okh = trace_hot(N_hot)
    print(f"hot traced: {okh.sum()}/{N_hot} ok, {time.time() - t0:.0f}s", flush=True)
    t0 = time.time()
    cold, okc = trace_cold(N_cold)
    print(f"cold traced: {okc.sum()}/{N_cold} ok, {time.time() - t0:.0f}s", flush=True)
    out = {}
    for name, paths, ok in (("hot", hot, okh), ("cold", cold, okc)):
        res = [resample(p, dt) for p, o in zip(paths, ok) if o]
        durs = np.array([len(r) * dt for r in res])
        temps = [T_at(name, r) for r in res]
        # temperatures outside the lattice: inlet / mixed outlet values
        for r_, T in zip(res, temps):
            if name == "hot":
                T[r_[:, 2] > Z_LAT1] = 60.0
                T[r_[:, 2] < Z_LAT0] = 31.84
            else:
                rad = np.hypot(r_[:, 0], r_[:, 1])
                outside = rad > R
                T[outside & (r_[:, 2] < 200)] = 20.0
                T[outside & (r_[:, 2] > 200)] = 56.98
        out[name] = dict(paths=res, temps=temps)
        print(name, "durations s: median %.1f, p10 %.1f, p90 %.1f, max %.1f" % (
            np.median(durs), np.percentile(durs, 10), np.percentile(durs, 90), durs.max()))
    np.save("paths_full.npy", out, allow_pickle=True)


if __name__ == "__main__":
    main()
