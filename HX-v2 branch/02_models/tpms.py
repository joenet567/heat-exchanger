"""TPMS level sets, geometry metrics (porosity, wetted area, hydraulic diameter, throat size) and voxel masks.

Convention: a 'labyrinth' (one fluid network) is the region {F(x) > c} of the level-set F with period a.
For the gyroid and diamond, F(-x) = -F(x), so the complementary labyrinth {F < c} is the inversion image
of {F > -c}: each labyrinth's flow/heat-transfer properties depend only on its own porosity.
A sheet heat exchanger uses labyrinth A = {F > cA}, labyrinth B = {F < cB}, wall = {cB <= F <= cA}.
"""
import numpy as np
from scipy import ndimage, optimize
from skimage import measure

TWO_PI = 2 * np.pi

def F_gyroid(x, y, z):
    return np.sin(x) * np.cos(y) + np.sin(y) * np.cos(z) + np.sin(z) * np.cos(x)

def F_diamond(x, y, z):
    return (np.sin(x) * np.sin(y) * np.sin(z) + np.sin(x) * np.cos(y) * np.cos(z)
            + np.cos(x) * np.sin(y) * np.cos(z) + np.cos(x) * np.cos(y) * np.sin(z))

def F_primitive(x, y, z):
    return np.cos(x) + np.cos(y) + np.cos(z)

FUNCS = {"gyroid": F_gyroid, "diamond": F_diamond, "primitive": F_primitive}

def field(kind, n, a=1.0, offset=0.0):
    """F sampled at voxel centres of an n^3 grid over one unit cell [0,a)^3 (phase in radians: x*2pi/a)."""
    s = (np.arange(n) + 0.5) / n * TWO_PI + offset
    X, Y, Z = np.meshgrid(s, s, s, indexing="ij")
    return FUNCS[kind](X, Y, Z)

def porosity(kind, c, n=256):
    return float(np.mean(field(kind, n) > c))

def c_for_porosity(kind, phi, n=192):
    """isovalue c such that the labyrinth {F > c} has volume fraction phi."""
    Fv = np.sort(field(kind, n).ravel())
    return float(Fv[int(round((1 - phi) * Fv.size))])

def area_density(kind, c, n=160):
    """Wetted area of the isosurface F = c per unit-cell volume, for a = 1 (scale as 1/a)."""
    s = np.arange(n + 1) / n * TWO_PI           # include the periodic end point
    X, Y, Z = np.meshgrid(s, s, s, indexing="ij")
    Fv = FUNCS[kind](X, Y, Z)
    verts, faces, _, _ = measure.marching_cubes(Fv, level=c, spacing=(1.0 / n,) * 3)
    return float(measure.mesh_surface_area(verts, faces))

def labyrinth_geometry(kind, c, a):
    """True-geometry metrics for the labyrinth {F > c} with cell size a [m]."""
    phi = porosity(kind, c)
    Sv = area_density(kind, c) / a               # m^2/m^3
    return dict(phi=phi, Sv=Sv, Dh=4 * phi / Sv)

def voxel_fluid(kind, c, n, periodic=True):
    """Fluid voxel mask (n^3) of the labyrinth {F > c}, largest periodic component kept."""
    import voxfoam
    fl = field(kind, n) > c
    return voxfoam.largest_periodic_component(fl, (True, True, True))

def throat_diameter(kind, c, a, n=128):
    """Largest sphere diameter that can percolate along x through the labyrinth (2 cells long, periodic y,z)."""
    fl = field(kind, n) > c
    fl2 = np.concatenate([fl, fl, fl], axis=0)    # 3 cells along x
    # periodic in y, z: pad by wrap so that the EDT sees neighbouring cells
    pad = n // 2
    flp = np.pad(fl2, ((0, 0), (pad, pad), (pad, pad)), mode="wrap")
    edt = ndimage.distance_transform_edt(flp) * (a / n)
    edt = edt[:, pad:-pad, pad:-pad]
    def percolates(r):
        m = edt >= r
        lab, nl = ndimage.label(m)
        left = set(np.unique(lab[n // 2])) - {0}       # a slice in the first cell
        right = set(np.unique(lab[2 * n + n // 2])) - {0}
        return len(left & right) > 0
    lo, hi = 0.0, float(edt.max())
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if percolates(mid) else (lo, mid)
    return 2 * lo

def sheet_geometry(kind, cA, cB, a, n=160):
    """Two-labyrinth sheet: A = {F > cA}, B = {F < cB}, wall between. Returns porosities, areas,
    hydraulic diameters, wall volume fraction and wall-thickness statistics [m]."""
    phiA = porosity(kind, cA)
    phiB = 1 - porosity(kind, cB)
    SA = area_density(kind, cA) / a
    SB = area_density(kind, cB) / a
    # wall thickness: distance from the A-surface through the wall to the B-surface (via EDT of B region)
    m = n
    Fv = field(kind, m)
    B = Fv < cB
    dB = ndimage.distance_transform_edt(~np.pad(B, m // 4, mode="wrap")) * (a / m)
    dB = dB[m // 4:-m // 4, m // 4:-m // 4, m // 4:-m // 4]
    # voxels of A adjacent to the wall: their distance to B approximates local wall thickness
    A = Fv > cA
    edge = A & ~ndimage.binary_erosion(A, iterations=1)
    t = dB[edge] - 0.5 * a / m
    return dict(phiA=phiA, phiB=phiB, phiW=1 - phiA - phiB, SvA=SA, SvB=SB,
                DhA=4 * phiA / SA, DhB=4 * phiB / SB, t_min=float(np.percentile(t, 1)),
                t_mean=float(t.mean()), t_max=float(np.percentile(t, 99)))

def throat_table(kind, phis, a=1.0, n=96):
    return {f"{p:.2f}": throat_diameter(kind, c_for_porosity(kind, p), a, n=n) for p in phis}
