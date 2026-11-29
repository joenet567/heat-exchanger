"""Quarter (90-degree wedge, x>=0, y>=0) exact HX-v2 gyroid lattice for the PRINT version of the cartridge.
Same design equation as make_cad_lattice.py / make_exact_gyroid_slice.m: metal = cB < F < cA, a = 5.5 mm,
header skins (end skin z' <= 1 / >= LT-1: B closed; side band r >= 36.5 in the header zones: A closed).
Core shortened to 132 mm (6 x 22 mm, 24 cells) so the quarter print is 244.5 mm tall (fits a 256 mm printer).
Housing frame: z = 0 at the bottom of the hot-outlet spigot; lattice from z = 37.5 to 207.0.
Usage: python3 make_quarter_lattice.py <piece 1|2|3>"""
import sys, gc, numpy as np, trimesh, pymeshlab
from skimage import measure
a, cA, cB = 5.5, 0.3094, -0.7662
R, TS, LH, LC, Z0 = 37.5, 1.0, 18.75, 132.0, 37.5
LT = 2 * LH + LC                          # 169.5 lattice length
h = 0.2
k = 2 * np.pi / a
CUTS = [0.0, 56.5, 113.0, LT]
TARGET = 450_000

def field(X, Y, Zl):
    F = np.sin(k*X)*np.cos(k*Y) + np.sin(k*Y)*np.cos(k*Zl) + np.sin(k*Zl)*np.cos(k*X)
    f = np.maximum(F - cA, cB - F)
    r = np.hypot(X, Y)
    end = (Zl <= TS) | (Zl >= LT - TS)
    side = (r >= R - TS) & ((Zl < LH) | (Zl > LT - LH)) & ~end
    f = np.where(end, F - cA, f)
    f = np.where(side, cB - F, f)
    f = np.maximum(f, r - R)
    return np.maximum(f, np.maximum(-X, -Y))      # keep the x >= 0, y >= 0 quarter

def build(i):
    z0, z1 = CUTS[i - 1], CUTS[i]
    xs = np.arange(-1.0, R + 1 + 1e-9, h)
    zs = np.arange(z0 - 1, z1 + 1 + 1e-9, h)
    X, Y, Zl = np.meshgrid(xs, xs, zs, indexing='ij')
    f = np.maximum(field(X, Y, Zl), np.maximum(z0 - Zl, Zl - z1)).astype(np.float32)
    del X, Y, Zl; gc.collect()
    f[np.abs(f) < 1e-6] = 1e-6
    v, fc, _, _ = measure.marching_cubes(f, 0.0, spacing=(h, h, h), allow_degenerate=False)
    del f; gc.collect()
    v += [xs[0], xs[0], zs[0] + Z0]
    raw = len(fc)
    ms = pymeshlab.MeshSet(); ms.add_mesh(pymeshlab.Mesh(v, fc)); del v, fc; gc.collect()
    ms.meshing_remove_duplicate_vertices()
    ms.meshing_decimation_quadric_edge_collapse(targetfacenum=TARGET, qualitythr=0.5, preservenormal=True,
        preservetopology=True, optimalplacement=True, planarquadric=True, autoclean=True)
    m = ms.current_mesh()
    t = trimesh.Trimesh(m.vertex_matrix(), m.face_matrix(), process=True)
    trimesh.repair.fix_normals(t)
    comps = t.split(only_watertight=False)
    sizes = sorted([len(c.faces) for c in comps], reverse=True)
    out = 'HXv2_quarter_print_lattice_part%d_of_3.stl' % i
    t.export(out)
    print(out, 'raw', raw, 'faces', len(t.faces), 'watertight', t.is_watertight, 'components', len(comps), sizes[:6],
          'bounds', np.round(t.bounds, 2).tolist(),
          'metal frac %.3f' % (abs(t.volume) / (np.pi * R**2 / 4 * (z1 - z0))), flush=True)

build(int(sys.argv[1]))
