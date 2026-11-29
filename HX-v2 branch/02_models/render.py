"""Sphere-tracing renderer for the implicit cartridge geometry (no GPU needed).
Surfaces facing labyrinth A (hot) are red, facing B (cold) blue, other solids grey; cut planes darker grey."""
import numpy as np
import cartridge_geom as cg

def _sdf_points(P, pts, cut):
    X, Y, Z = pts[:, 0], pts[:, 1], pts[:, 2]
    s, zz = cg.build_sdf(P, X, Y, Z, cut=cut)
    return s, zz

def render(P, width=520, height=760, cam_dist=None, elev=18, azim=-55, cut=0.0, fov=28, max_steps=220,
           light=(-0.4, -0.7, 0.6), bg=(1, 1, 1), centre=None):
    (x0, x1), (y0, y1), (z0, z1) = cg.extents(P)
    centre = np.array([0.5 * (x0 + x1) - 0.004, 0.0, 0.5 * (z0 + z1)]) if centre is None else np.asarray(centre, float)
    span = max(x1 - x0, z1 - z0)
    if cam_dist is None:
        cam_dist = 2.3 * span
    el, az = np.radians(elev), np.radians(azim)
    fwd = -np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])
    cam = centre - fwd * cam_dist
    up0 = np.array([0, 0, 1.0])
    right = np.cross(fwd, up0); right /= np.linalg.norm(right)
    up = np.cross(right, fwd)
    t = np.tan(np.radians(fov) / 2)
    u = (np.arange(width) + 0.5) / width * 2 - 1
    v = (np.arange(height) + 0.5) / height * 2 - 1
    U, Vv = np.meshgrid(u * t * width / height, -v * t, indexing="xy")
    dirs = fwd[None, None, :] + U[..., None] * right + Vv[..., None] * up
    dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
    D = dirs.reshape(-1, 3)
    n = D.shape[0]
    tt = np.full(n, 0.6 * cam_dist)
    hit = np.zeros(n, bool)
    alive = np.ones(n, bool)
    tmax = cam_dist * 2.0
    eps = 0.05e-3
    for _ in range(max_steps):
        idx = np.flatnonzero(alive)
        if idx.size == 0:
            break
        p = cam + D[idx] * tt[idx, None]
        s, _ = _sdf_points(P, p, cut)
        done = s < eps
        hit[idx[done]] = True
        alive[idx[done]] = False
        step = np.maximum(0.7 * s, 0.04e-3)
        tt[idx[~done]] += step[~done]
        far = tt > tmax
        alive &= ~far
    img = np.tile(np.array(bg, float), (n, 1))
    hi = np.flatnonzero(hit)
    p = cam + D[hi] * tt[hi, None]
    h = 0.03e-3
    gx = (_sdf_points(P, p + [h, 0, 0], cut)[0] - _sdf_points(P, p - [h, 0, 0], cut)[0])
    gy = (_sdf_points(P, p + [0, h, 0], cut)[0] - _sdf_points(P, p - [0, h, 0], cut)[0])
    gz = (_sdf_points(P, p + [0, 0, h], cut)[0] - _sdf_points(P, p - [0, 0, h], cut)[0])
    nrm = np.stack([gx, gy, gz], 1)
    nrm /= np.linalg.norm(nrm, axis=1, keepdims=True) + 1e-12
    toward_cam = -fwd
    L = toward_cam + np.array(light, float) * 0.6
    L /= np.linalg.norm(L)
    lam = np.clip(nrm @ L, 0, 1)
    Hh = (L + toward_cam); Hh /= np.linalg.norm(Hh)
    spec = np.clip(nrm @ Hh, 0, 1) ** 30
    shade = 0.28 + 0.72 * lam
    # classify surface: lattice A side, lattice B side, cut plane, other
    s0, zz = _sdf_points(P, p, cut)
    k = 2 * np.pi / P["a"]
    F, G = cg._F_and_grad(P["kind"], p[:, 0], p[:, 1], p[:, 2] - zz["z_lat0"], k)
    r = np.hypot(p[:, 0], p[:, 1])
    in_lat = (r < P["D_core"] / 2 - 0.2e-3) & (p[:, 2] > zz["z_lat0"]) & (p[:, 2] < zz["z_lat1"])
    on_cut = np.abs(p[:, 1] - cut) < 0.08e-3 if cut is not None else np.zeros(len(p), bool)
    col = np.tile(np.array([0.72, 0.72, 0.74]), (len(p), 1))
    dA, dB = np.abs(F - P["cA"]) / G, np.abs(F - P["cB"]) / G
    a_side = in_lat & (dA < dB) & ~on_cut
    b_side = in_lat & (dB <= dA) & ~on_cut
    col[a_side] = [0.86, 0.30, 0.25]
    col[b_side] = [0.25, 0.47, 0.86]
    col[on_cut] = [0.45, 0.45, 0.47]
    img[hi] = np.clip(col * shade[:, None] + 0.18 * spec[:, None], 0, 1)
    return img.reshape(height, width, 3)
