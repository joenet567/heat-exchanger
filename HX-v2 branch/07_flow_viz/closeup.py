"""Close-up block of the HX-v2 core (2 x 2 x 3 gyroid cells, mid-core): wall mesh + dense particle paths."""
import numpy as np
from skimage import measure
import trace_particles as tr
from macro_model import Z_LAT0

A = tr.A_MM
NX, NY, NZ = 2, 2, 3
ZL0 = 29 * A                                   # lattice-frame height of the block bottom (mid-core)
X0, X1 = 0.0, NX * A
Y0, Y1 = 0.0, NY * A
Z0, Z1 = Z_LAT0 + ZL0, Z_LAT0 + ZL0 + NZ * A   # Fusion frame


def wall_mesh(per_cell=22):
    h = A / per_cell
    xs = np.arange(X0 - h, X1 + 1.5 * h, h)
    ys = np.arange(Y0 - h, Y1 + 1.5 * h, h)
    zs = np.arange(Z0 - h, Z1 + 1.5 * h, h)
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    P = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)
    F, g = tr.F_grad(P)
    G = np.maximum(np.linalg.norm(g, axis=1), 0.35 * tr.K)
    wall = np.maximum((F - tr.CA) / G, (tr.CB - F) / G).reshape(X.shape)
    box = np.maximum.reduce([X0 - X, X - X1, Y0 - Y, Y - Y1, Z0 - Z, Z - Z1])
    sdf = np.maximum(wall, box)
    v, f, n, _ = measure.marching_cubes(sdf, 0.0, spacing=(h, h, h))
    v += np.array([xs[0], ys[0], zs[0]])
    # classify triangles: caps (on a box face), A side (hot), B side (cold)
    eps = 1e-3
    on = np.stack([np.abs(v[:, 0] - X0) < eps, np.abs(v[:, 0] - X1) < eps, np.abs(v[:, 1] - Y0) < eps,
                   np.abs(v[:, 1] - Y1) < eps, np.abs(v[:, 2] - Z0) < eps, np.abs(v[:, 2] - Z1) < eps], 1)
    cap = np.zeros(len(f), bool)
    for k in range(6):
        cap |= on[f[:, 0], k] & on[f[:, 1], k] & on[f[:, 2], k]
    cen = v[f].mean(1)
    Fc, _ = tr.F_grad(cen)
    sideA = (~cap) & (Fc > 0.5 * (tr.CA + tr.CB))
    sideB = (~cap) & ~sideA
    # vertex normals: into the fluid (A side: +grad F, B side: -grad F); caps get their own vertices + face normals
    _, gv = tr.F_grad(v)
    gv /= np.linalg.norm(gv, axis=1, keepdims=True) + 1e-12
    fa, fb, fcap = f[sideA], f[sideB], f[cap]
    nrm = np.zeros_like(v)
    nrm[fa.ravel()] = gv[fa.ravel()]
    nrm[fb.ravel()] = -gv[fb.ravel()]
    # cap vertices: one copy per (vertex, box plane), with the plane normal
    planes = np.array([[-1, 0, 0], [1, 0, 0], [0, -1, 0], [0, 1, 0], [0, 0, -1], [0, 0, 1]], float)
    tri_plane = np.zeros(len(fcap), int)
    for k in range(6):
        m = on[fcap[:, 0], k] & on[fcap[:, 1], k] & on[fcap[:, 2], k]
        tri_plane[m] = k
    key = fcap * 6 + tri_plane[:, None]
    ukey, inv = np.unique(key.ravel(), return_inverse=True)
    cv = v[ukey // 6]
    cn = planes[ukey % 6]
    fcap_local = inv.reshape(-1, 3)
    # drop unused vertices of the side mesh, reindex
    used = np.unique(np.concatenate([fa.ravel(), fb.ravel()]))
    remap = -np.ones(len(v), int); remap[used] = np.arange(len(used))
    V = np.concatenate([v[used], cv]); Nn = np.concatenate([nrm[used], cn])
    Fa, Fb = remap[fa], remap[fb]
    Fc = fcap_local + len(used)
    f = np.concatenate([Fa, Fb, Fc])
    groups = dict(A=[0, len(Fa)], B=[len(Fa), len(Fb)], cap=[len(Fa) + len(Fb), len(Fc)])
    v = (V, Nn)
    return v, f, groups


def seed_face(lab, n, top):
    out = []
    zf = Z1 - 0.05 if top else Z0 + 0.05
    U = np.array([0, 0, -1.0]) if lab == "A" else np.array([0, 0, 1.0])
    while sum(len(o) for o in out) < n:
        m = 4000
        p = np.column_stack([tr.rng.uniform(X0 + 0.05, X1 - 0.05, m), tr.rng.uniform(Y0 + 0.05, Y1 - 0.05, m),
                             np.full(m, zf)])
        F, g = tr.F_grad(p)
        G = np.linalg.norm(g, axis=1)
        inside = (F > tr.CA + 0.08 * G) if lab == "A" else (F < tr.CB - 0.08 * G)
        p = p[inside]
        u = tr.micro(lab, np.repeat(U[None], len(p), 0), p)[:, 2] * np.sign(U[2])
        u = np.maximum(u, 0)
        keep = tr.rng.random(len(p)) < u / u.max()
        out.append(p[keep])
    return np.concatenate(out)[:n]


def trace_block(lab, n, U):
    p = seed_face(lab, n, top=(U < 0))
    Uv = np.array([0, 0, U])
    vel = lambda x, idx: tr.micro(lab, np.repeat(Uv[None], len(x), 0), x) * 1e3

    def fix(x, idx):
        return tr.keep_in(lab, x, margin=0.06)

    def done(x, idx):
        return (x[:, 0] < X0) | (x[:, 0] > X1) | (x[:, 1] < Y0) | (x[:, 1] > Y1) | (x[:, 2] < Z0) | (x[:, 2] > Z1)
    paths, t = tr.integrate(p, vel, done, fix, ds=0.03, dt_max=0.005, t_max=6.0, rec=2)
    return [pa for pa, tt in zip(paths, t) if tt < 5.9]


def clip_to_box(path):
    """trim the last sample to the box face so particles vanish exactly at the face."""
    q = path.copy()
    q[:, 0] = np.clip(q[:, 0], X0, X1); q[:, 1] = np.clip(q[:, 1], Y0, Y1); q[:, 2] = np.clip(q[:, 2], Z0, Z1)
    return q


def main():
    (v, nrm), f, groups = wall_mesh()
    print("mesh: %d verts, %d tris" % (len(v), len(f)), groups)
    Uh = tr.Q_HOT / (np.pi * (tr.R * 1e-3) ** 2)
    Uc = tr.Q_COLD / (np.pi * (tr.R * 1e-3) ** 2)
    hot = trace_block("A", 320, -Uh)
    cold = trace_block("B", 320, Uc)
    print("close-up paths", len(hot), len(cold))
    rc = np.hypot(0.5 * (X0 + X1), 0.5 * (Y0 + Y1))
    T = {}
    for name, fld in (("hot", tr.TF["hot"]), ("cold", tr.TF["cold"])):
        T[name] = [float(tr.bilin(fld, np.array([rc]), np.array([z]))[0]) for z in (Z0, Z1)]
    print("block temperatures (bottom, top)", T)
    np.save("closeup.npy", dict(v=v, n=nrm, f=f, groups=groups, hot=[clip_to_box(p) for p in hot],
                                cold=[clip_to_box(p) for p in cold], box=[X0, X1, Y0, Y1, Z0, Z1], T=T),
            allow_pickle=True)


if __name__ == "__main__":
    main()
