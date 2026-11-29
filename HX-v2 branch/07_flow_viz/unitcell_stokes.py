"""Creeping (Stokes) flow through one periodic gyroid unit cell, for each labyrinth of the HX-v2 sheet lattice.

Lattice Boltzmann D3Q19, TRT collision (magic parameter 3/16), linear equilibrium (exact Stokes limit),
half-way bounce-back on the voxel walls, uniform body force. Fully periodic cell of size a.

Labyrinth A (hot, wastewater):  {F > cA}, porosity 0.40
Labyrinth B (cold, clean water): {F < cB}, porosity 0.25
F = sin X cos Y + sin Y cos Z + sin Z cos X, X = 2*pi*x/a.

The gyroid is invariant under the cyclic swap (x,y,z) -> (y,z,x), so one solve with the force along z gives
the x and y solutions by permutation. Output: W[i] = velocity field for a unit SUPERFICIAL velocity along axis i
(cell-volume average of W[i] equals e_i), so the local velocity anywhere in the core is u = sum_i U_i W[i],
where U is the cartridge-scale (Darcy) superficial velocity.
"""
import json, sys, time
import numpy as np
from numba import njit, prange

A_CELL = 5.5e-3
CA, CB = 0.30941653783385165, -0.7661821892289471

E = np.array([[0, 0, 0],
              [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1],
              [1, 1, 0], [-1, -1, 0], [1, -1, 0], [-1, 1, 0],
              [1, 0, 1], [-1, 0, -1], [1, 0, -1], [-1, 0, 1],
              [0, 1, 1], [0, -1, -1], [0, 1, -1], [0, -1, 1]], dtype=np.int64)
W = np.array([1 / 3] + [1 / 18] * 6 + [1 / 36] * 12)
OPP = np.array([0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 12, 11, 14, 13, 16, 15, 18, 17], dtype=np.int64)


def gyroid_F(n):
    s = (np.arange(n) + 0.5) / n * 2 * np.pi
    X, Y, Z = np.meshgrid(s, s, s, indexing="ij")
    return np.sin(X) * np.cos(Y) + np.sin(Y) * np.cos(Z) + np.sin(Z) * np.cos(X)


@njit(parallel=True, cache=True)
def step(f, fn, solid, force, om_p, om_m, E, W, OPP):
    n = solid.shape[0]
    for i in prange(n):
        for j in range(n):
            for k in range(n):
                if solid[i, j, k]:
                    continue
                rho = 0.0
                jx = 0.0; jy = 0.0; jz = 0.0
                for q in range(19):
                    fq = f[q, i, j, k]
                    rho += fq
                    jx += fq * E[q, 0]; jy += fq * E[q, 1]; jz += fq * E[q, 2]
                jx += 0.5 * force[0]; jy += 0.5 * force[1]; jz += 0.5 * force[2]
                for q in range(19):
                    qb = OPP[q]
                    eu = E[q, 0] * jx + E[q, 1] * jy + E[q, 2] * jz
                    ef = E[q, 0] * force[0] + E[q, 1] * force[1] + E[q, 2] * force[2]
                    fp = 0.5 * (f[q, i, j, k] + f[qb, i, j, k])
                    fm = 0.5 * (f[q, i, j, k] - f[qb, i, j, k])
                    eqp = W[q] * rho
                    eqm = W[q] * 3.0 * eu
                    post = f[q, i, j, k] - om_p * (fp - eqp) - om_m * (fm - eqm) \
                        + (1.0 - 0.5 * om_m) * W[q] * 3.0 * ef
                    ii = (i + E[q, 0]) % n
                    jj = (j + E[q, 1]) % n
                    kk = (k + E[q, 2]) % n
                    if solid[ii, jj, kk]:
                        fn[qb, i, j, k] = post          # half-way bounce-back
                    else:
                        fn[q, ii, jj, kk] = post


@njit(parallel=True, cache=True)
def velocity(f, solid, force, E):
    n = solid.shape[0]
    u = np.zeros((3, n, n, n))
    for i in prange(n):
        for j in range(n):
            for k in range(n):
                if solid[i, j, k]:
                    continue
                rho = 0.0
                jx = 0.0; jy = 0.0; jz = 0.0
                for q in range(19):
                    fq = f[q, i, j, k]
                    rho += fq
                    jx += fq * E[q, 0]; jy += fq * E[q, 1]; jz += fq * E[q, 2]
                u[0, i, j, k] = (jx + 0.5 * force[0]) / rho
                u[1, i, j, k] = (jy + 0.5 * force[1]) / rho
                u[2, i, j, k] = (jz + 0.5 * force[2]) / rho
    return u


def solve(fluid, axis=2, tau=1.0, tol=1e-8, max_steps=60000, log=True):
    n = fluid.shape[0]
    solid = ~fluid
    om_p = 1.0 / tau
    lam = 3.0 / 16.0
    tau_m = lam / (tau - 0.5) + 0.5
    om_m = 1.0 / tau_m
    force = np.zeros(3); force[axis] = 1e-6
    f = np.zeros((19, n, n, n))
    for q in range(19):
        f[q][fluid] = W[q]
    fn = f.copy()
    last, t0 = None, time.time()
    for it in range(1, max_steps + 1):
        step(f, fn, solid, force, om_p, om_m, E, W, OPP)
        f, fn = fn, f
        if it % 500 == 0:
            u = velocity(f, solid, force, E)
            m = u[axis][fluid].mean()
            if log:
                print(f"  step {it:6d}  <u> {m:.6e}  ({time.time() - t0:.0f}s)", flush=True)
            if last is not None and abs(m - last) < tol * abs(m):
                break
            last = m
    nu = (tau - 0.5) / 3.0
    u = velocity(f, solid, force, E)
    U_sup = u[axis].sum() / n ** 3            # superficial velocity (lattice units)
    K_lu = U_sup * nu / force[axis]           # permeability in lattice units (dx = 1)
    return u, K_lu, it


def permute_to_axes(uz):
    """Given the solution for a force along z, return solutions for forces along x, y, z.
    With M(x,y,z) = (y,z,x) (a symmetry of the gyroid), v(p) = M u(M^-1 p) solves the problem with force M e.
    M e_z = e_y and M e_y = e_x. In array form T1 = transpose(1,2,0) gives a'(i,j,k) = a(k,i,j)."""
    ux, uy, uzc = uz
    T1 = lambda a: np.transpose(a, (1, 2, 0))
    T2 = lambda a: np.transpose(a, (2, 0, 1))
    return {"x": np.stack([T2(uzc), T2(ux), T2(uy)]),
            "y": np.stack([T1(uy), T1(uzc), T1(ux)]),
            "z": uz}


def main(n=48, out="unitcell_fields.npz"):
    Fv = gyroid_F(n)
    # symmetry check of the voxel mask
    assert np.allclose(Fv, np.transpose(Fv, (1, 2, 0)), atol=1e-12), "cyclic symmetry broken on the grid"
    res = {}
    fields = {}
    for name, fluid in (("A", Fv > CA), ("B", Fv < CB)):
        phi = fluid.mean()
        print(f"labyrinth {name}: porosity {phi:.4f}", flush=True)
        u, K_lu, it = solve(fluid, axis=2)
        dx = A_CELL / n
        K = K_lu * dx * dx
        sol = permute_to_axes(u)
        # normalise to unit superficial velocity along each axis
        Wn = []
        for i, ax in enumerate("xyz"):
            v = sol[ax]
            Us = v[i].sum() / n ** 3
            Wn.append(v / Us)
            # off-axis mean should be ~0
            print(f"  force {ax}: superficial mean = {[float(v[c].sum() / n**3 / Us) for c in range(3)]}")
        fields[name] = np.stack(Wn).astype(np.float32)        # (3 forcing, 3 comp, n, n, n)
        res[name] = dict(phi=float(phi), K=float(K), steps=it)
        print(f"  K = {K:.4e} m^2 after {it} steps", flush=True)
    np.savez_compressed(out, A=fields["A"], B=fields["B"], n=n, a=A_CELL, cA=CA, cB=CB)
    json.dump(res, open(out.replace(".npz", ".json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 48
    main(n, out=sys.argv[2] if len(sys.argv) > 2 else "unitcell_fields.npz")
