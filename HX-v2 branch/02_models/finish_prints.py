"""Post-process the print meshes written by make_prints.py:
 * a ~1.5 M-face print copy of the 3.4 M-face display cut-away (topology-preserving quadric decimation, so it
   stays one watertight solid) exported as a compressed 3MF under 30 MB, slicer-ready
 * a 400k-face light copy of the same model for CAD import (also watertight)
 * mesh checks for every print file -> mesh_info.json (read by make_report.py)"""
import json, os, zipfile
import numpy as np, trimesh, pymeshlab

OUT = "deliver/05_cad_print/"
info = {}

def check(m):
    return dict(faces=int(len(m.faces)), watertight=bool(m.is_watertight), winding=bool(m.is_winding_consistent),
                bbox_mm=np.round(m.bounds, 1).tolist(),
                volume_cm3=round(float(m.volume) / 1e3, 2) if m.is_watertight else None)

full = trimesh.load(OUT + "HXv2_display_cutaway_1to1.stl", process=True)
info["cutaway_full"] = check(full)
print("full", info["cutaway_full"], flush=True)
ms = pymeshlab.MeshSet()
ms.add_mesh(pymeshlab.Mesh(full.vertices, full.faces))
del full
ms.meshing_decimation_quadric_edge_collapse(targetfacenum=1_500_000, qualitythr=0.3, preserveboundary=True,
                                            preservenormal=True, preservetopology=True, optimalplacement=True,
                                            planarquadric=True, autoclean=True)
ms.meshing_repair_non_manifold_edges()
ms.meshing_repair_non_manifold_vertices()
ms.meshing_remove_duplicate_faces()
ms.meshing_remove_unreferenced_vertices()
mm = ms.current_mesh()
d = trimesh.Trimesh(mm.vertex_matrix(), mm.face_matrix(), process=True)
trimesh.repair.fix_normals(d)
c = check(d)
print("decimated", c, flush=True)
if not c["watertight"]:
    # report the defect size instead of shipping a broken print file silently
    edges = d.edges_sorted
    _, counts = np.unique(edges, axis=0, return_counts=True)
    print("open/non-manifold edges:", int(np.sum(counts != 2)), flush=True)
d.export(OUT + "HXv2_display_cutaway_1to1.3mf")
c["3mf_MB"] = round(os.path.getsize(OUT + "HXv2_display_cutaway_1to1.3mf") / 1e6, 1)
if c["volume_cm3"] and info["cutaway_full"]["volume_cm3"]:
    c["volume_change_pct"] = round(100 * (c["volume_cm3"] / info["cutaway_full"]["volume_cm3"] - 1), 2)
info["cutaway"] = c
# light copy for CAD import (Fusion/SolidWorks): continue the same topology-preserving decimation to 400k faces
ms.meshing_decimation_quadric_edge_collapse(targetfacenum=400_000, qualitythr=0.3, preserveboundary=True,
                                            preservenormal=True, preservetopology=True, optimalplacement=True,
                                            planarquadric=True, autoclean=True)
ms.meshing_repair_non_manifold_edges()
ms.meshing_repair_non_manifold_vertices()
mm = ms.current_mesh()
light = trimesh.Trimesh(mm.vertex_matrix(), mm.face_matrix(), process=True)
trimesh.repair.fix_normals(light)
light.export(OUT + "HXv2_display_cutaway_1to1_LIGHT_for_CAD.stl")
del ms
for key, name in (("cutaway_light", "HXv2_display_cutaway_1to1_LIGHT_for_CAD.stl"),
                  ("demonstrator_hot_side_red", "HXv2_lattice_demonstrator_2to1_hot_side_red.stl"),
                  ("demonstrator_cold_side_blue", "HXv2_lattice_demonstrator_2to1_cold_side_blue.stl")):
    m = trimesh.load(OUT + name, process=True)
    info[key] = check(m)
    print(key, info[key], flush=True)
with zipfile.ZipFile(OUT + "HXv2_lattice_demonstrator_2to1_two_colour.3mf") as z:
    info["demonstrator_3mf_entries"] = z.namelist()
json.dump(info, open(OUT + "mesh_info.json", "w"), indent=1)
print("DONE")
