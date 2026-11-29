"""Gyroid lattice of the full HX-v2 core (with end skins and header side skins) as light STL pieces for the Fusion
model (mesh bodies). Same implicit geometry as the print files (cartridge_geom.build_sdf), lattice only, in the
Fusion frame: z = 0 at the bottom of the hot-outlet port spigot, z up, cold ports along +x, millimetres.
The core is cut into z-slabs that share their boundary planes (open seams, boundaries preserved by the
decimation) so each piece stays a small file.
usage: python3 make_fusion_lattice.py [out_dir] [h_mm] [faces_per_piece]
"""
import sys, json, gc, time
import numpy as np
import trimesh, pymeshlab
from skimage import measure
import cartridge_geom as cg

P = json.load(open("deliver/04_design/HXv2_design_params.json"))
OUT = sys.argv[1] if len(sys.argv) > 1 else "deliver/05_cad_print/fusion_lattice/"
h = (float(sys.argv[2]) if len(sys.argv) > 2 else 0.30) * 1e-3
TARGET = int(sys.argv[3]) if len(sys.argv) > 3 else 150_000
import os
os.makedirs(OUT, exist_ok=True)

R, Lc, Lh, Lp, Lport, ts, tseal = (P[k] for k in ("D_core", "L_core", "L_hdr", "L_plenum", "L_port", "t_shell", "t_seal"))
R = R / 2
z_lat0 = Lport + Lp
z_h1, z_h2 = z_lat0 + Lh, z_lat0 + Lh + Lc
z_lat1 = z_h2 + Lh
k = 2 * np.pi / P["a"]

def lattice_sdf(X, Y, Z):
    """Wall SDF (negative = metal) of the lattice region only; identical to the lattice part of build_sdf."""
    r = np.sqrt(X * X + Y * Y)
    F, G = cg._F_and_grad(P["kind"], X, Y, Z - z_lat0, k)
    dA, dB = (F - P["cA"]) / G, (P["cB"] - F) / G
    lat = np.maximum(dA, dB)
    end_skin = (Z <= z_lat0 + tseal) | (Z >= z_lat1 - tseal)
    in_hdr = ((Z >= z_lat0) & (Z <= z_h1)) | ((Z >= z_h2) & (Z <= z_lat1))
    side_skin = in_hdr & (r >= R - tseal)
    lat = np.where(end_skin, dA, lat)
    lat = np.where(side_skin & ~end_skin, dB, lat)
    return np.maximum(lat, np.maximum(cg.cyl(r, R), cg.slab(Z, z_lat0, z_lat1)))

xs = np.arange(-R - 2 * h, R + 2 * h + 1e-12, h)
zs = np.arange(z_lat0 - 2 * h, z_lat1 + 2 * h + 1e-12, h)
n_pieces = int(np.ceil((z_lat1 - z_lat0) / 0.040))
edges = np.linspace(0, len(zs) - 1, n_pieces + 1).round().astype(int)
info = []
t0 = time.time()
for p in range(n_pieces):
    i0, i1 = edges[p], edges[p + 1]
    zz = zs[i0:i1 + 1]                       # share boundary plane with the next piece
    X, Y, Z = np.meshgrid(xs, xs, zz, indexing="ij")
    f = lattice_sdf(X, Y, Z).astype(np.float32)
    del X, Y, Z; gc.collect()
    f[0] = f[-1] = 1.0; f[:, 0] = f[:, -1] = 1.0  # closed in x, y (outside the cylinder anyway)
    v, fc, _, _ = measure.marching_cubes(f, level=0.0, spacing=(h, h, h), allow_degenerate=False)
    del f; gc.collect()
    v = v + np.array([xs[0], xs[0], zz[0]])
    ms = pymeshlab.MeshSet()
    ms.add_mesh(pymeshlab.Mesh(v * 1e3, fc))         # millimetres
    n_raw = len(fc); del v, fc; gc.collect()
    ms.meshing_remove_duplicate_vertices()
    ms.meshing_decimation_quadric_edge_collapse(targetfacenum=TARGET, qualitythr=0.3, preserveboundary=True,
                                                boundaryweight=2.0, preservenormal=True, preservetopology=True,
                                                optimalplacement=True, planarquadric=True, autoclean=True)
    m = ms.current_mesh()
    tm = trimesh.Trimesh(m.vertex_matrix(), m.face_matrix(), process=True)
    trimesh.repair.fix_normals(tm)
    name = f"HXv2_lattice_part{p + 1}_of_{n_pieces}.stl"
    tm.export(OUT + name)
    info.append(dict(file=name, z_mm=[round(zz[0] * 1e3, 2), round(zz[-1] * 1e3, 2)], raw_faces=int(n_raw), faces=int(len(tm.faces))))
    print(info[-1], "%.0fs" % (time.time() - t0), flush=True)
    del ms, m, tm; gc.collect()
json.dump(dict(frame="Fusion model frame: z = 0 at bottom of hot-outlet spigot, mm", h_mm=h * 1e3, pieces=info,
               z_lattice_mm=[z_lat0 * 1e3, z_lat1 * 1e3]), open(OUT + "lattice_pieces.json", "w"), indent=1)
print("DONE")
