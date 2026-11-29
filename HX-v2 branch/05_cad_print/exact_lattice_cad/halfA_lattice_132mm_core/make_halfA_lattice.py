"""Exact HX-v2 gyroid lattice shortened to fit the half-A display housing (core 132 mm instead of 280 mm).
Same design equation as make_cad_lattice.py / make_exact_gyroid_slice.m: metal = cB < F < cA, a = 5.5 mm (cells
NOT scaled, 1:1), wastewater 0.40 / clean water 0.25, and both header zones with their skins:
  end skin z' <= 1 and z' >= LT - 1 (clean side closed, wastewater open to the cone plenums),
  side band r >= 36.5 in the header zones (wastewater side closed, clean water open to the ring manifolds).
Lattice length LT = 18.75 + 132 + 18.75 = 169.5 mm. Radius 37.3 mm = 75 mm bore minus 0.2 mm clearance for a
resin print; skins are defined from the 37.5 mm design bore, as in the MATLAB script.
Pieces, in the half-A housing frame (z = 0 at the bottom of the hot-outlet spigot, lattice z = 37.5 to 207):
  header_bottom      z' 0      - 18.75   print 1
  core_segment_22mm  z' 18.75  - 40.75   print 6 (22 mm = 4 cells, so every copy is identical and they stack)
  header_top         z' 150.75 - 169.5   print 1
Usage: python3 make_halfA_lattice.py <piece>"""
import sys, gc, numpy as np, trimesh, pymeshlab
from skimage import measure
a, cA, cB = 5.5, 0.3094, -0.7662
RDES, R, TS, LH, LC, Z0 = 37.5, 37.3, 1.0, 18.75, 132.0, 37.5
LT = 2 * LH + LC                          # 169.5
h = 0.2
k = 2 * np.pi / a
TARGET = 480_000
PIECES = {'header_bottom': (0.0, LH), 'core_segment_22mm': (LH, LH + 22.0), 'header_top': (LH + LC, LT)}

def field(X, Y, Zl):
    F = np.sin(k*X)*np.cos(k*Y) + np.sin(k*Y)*np.cos(k*Zl) + np.sin(k*Zl)*np.cos(k*X)
    f = np.maximum(F - cA, cB - F)
    r = np.hypot(X, Y)
    end = (Zl <= TS) | (Zl >= LT - TS)
    band = (r >= RDES - TS) & ((Zl < LH) | (Zl > LT - LH)) & ~end
    f = np.where(end, F - cA, f)
    f = np.where(band, cB - F, f)
    return np.maximum(f, r - R)

def build(name):
    z0, z1 = PIECES[name]
    xs = np.arange(-R - 1, R + 1 + 1e-9, h)
    zs = np.arange(z0 - 1, z1 + 1 + 1e-9, h)
    f = np.empty((len(xs), len(xs), len(zs)), np.float32)
    for i in range(0, len(xs), 60):
        X, Y, Zl = np.meshgrid(xs[i:i+60], xs, zs, indexing='ij')
        f[i:i+60] = np.maximum(field(X, Y, Zl), np.maximum(z0 - Zl, Zl - z1))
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
    t = trimesh.util.concatenate([c for c in comps if len(c.faces) >= 100])   # drop slivers that would float
    out = 'HXv2_halfA_lattice_%s.stl' % name
    t.export(out)
    print(out, 'raw', raw, 'faces', len(t.faces), 'watertight', t.is_watertight, 'components', len(comps), sizes[:8],
          'bounds', np.round(t.bounds, 2).tolist(), 'metal frac %.3f' % (abs(t.volume) / (np.pi * R**2 * (z1 - z0))), flush=True)

build(sys.argv[1])
