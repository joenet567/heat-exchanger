"""Exact HX-v2 gyroid lattice for the SolidWorks/Fusion cartridge, same equations as make_exact_gyroid_slice.m:
metal = cB < F < cA, a = 5.5 mm; header skins as in the design. Full disc R = 37.5 (fills the bore), no rim.
Pieces are written in the HOUSING frame (z = 0 at the bottom of the hot-outlet spigot, mm), so each STL drops
into place when inserted at the assembly origin. Usage: python3 make_cad_lattice.py <piece>"""
import sys, gc, numpy as np, trimesh, pymeshlab
from skimage import measure
a, cA, cB = 5.5, 0.3094, -0.7662
R, TS, LH, LC, Z0 = 37.5, 1.0, 18.75, 280.0, 37.5
LT = 2 * LH + LC                          # 317.5 lattice length
h = 0.2
k = 2 * np.pi / a
PIECES = {  # name: (z' start, z' end, kind, target faces)
    'header_bottom': (0.0, LH, 'hb', 550_000),
    'core_segment_22mm': (LH, LH + 22.0, 'core', 600_000),
    'core_end_16mm': (LH + 264.0, LH + 280.0, 'core', 450_000),
    'header_top': (LH + LC, LT, 'ht', 550_000),
}

def field(X, Y, Zl, kind):
    F = np.sin(k*X)*np.cos(k*Y) + np.sin(k*Y)*np.cos(k*Zl) + np.sin(k*Zl)*np.cos(k*X)
    f = np.maximum(F - cA, cB - F)
    r = np.hypot(X, Y)
    if kind in ('hb', 'ht'):
        end = (Zl <= TS) if kind == 'hb' else (Zl >= LT - TS)
        side = (r >= R - TS) & ~end
        f = np.where(end, F - cA, f)
        f = np.where(side, cB - F, f)
    return np.maximum(f, r - R)

def build(name):
    z0, z1, kind, target = PIECES[name]
    xs = np.arange(-R - 1, R + 1 + 1e-9, h)
    zs = np.arange(z0 - 1, z1 + 1 + 1e-9, h)
    f = np.empty((len(xs), len(xs), len(zs)), np.float32)
    for i in range(0, len(xs), 60):
        X, Y, Zl = np.meshgrid(xs[i:i+60], xs, zs, indexing='ij')
        f[i:i+60] = np.maximum(field(X, Y, Zl, kind), np.maximum(z0 - Zl, Zl - z1))
        del X, Y, Zl; gc.collect()
    f[np.abs(f) < 1e-6] = 1e-6
    v, fc, _, _ = measure.marching_cubes(f, 0.0, spacing=(h, h, h), allow_degenerate=False)
    del f; gc.collect()
    v += [xs[0], xs[0], zs[0] + Z0]          # to housing frame
    raw = len(fc)
    ms = pymeshlab.MeshSet(); ms.add_mesh(pymeshlab.Mesh(v, fc)); del v, fc; gc.collect()
    ms.meshing_remove_duplicate_vertices()
    ms.meshing_remove_connected_component_by_face_number(mincomponentsize=300)
    ms.meshing_decimation_quadric_edge_collapse(targetfacenum=target, qualitythr=0.5, preservenormal=True,
        preservetopology=True, optimalplacement=True, planarquadric=True, autoclean=True)
    m = ms.current_mesh()
    t = trimesh.Trimesh(m.vertex_matrix(), m.face_matrix(), process=True)
    trimesh.repair.fix_normals(t)
    out = 'HXv2_exact_lattice_%s.stl' % name
    t.export(out)
    print(name, 'raw', raw, 'faces', len(t.faces), 'watertight', t.is_watertight,
          'z %.2f-%.2f' % (t.bounds[0, 2], t.bounds[1, 2]), 'metal frac %.3f' % (abs(t.volume) / (np.pi * R**2 * (z1 - z0))), flush=True)

build(sys.argv[1])
