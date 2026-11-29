"""Print models from the final design parameters (display model: D_core 75 mm, core shortened to 120 mm).
usage: python3 make_prints.py [cutaway] [demo]      (default: both; then run finish_prints.py)
  cutaway: 1:1 half-section display model, 0.25 mm sampling, slab-wise marching cubes with interior decimation
           -> HXv2_display_cutaway_1to1.stl (~3.4 M faces, watertight; needs ~4 GB RAM)
  demo:    2:1 lattice block (4 x 4 x 3 cells), dividing wall split at its mid-surface into the face wetted by the
           wastewater (red) and the face wetted by the clean water (blue) -> two STLs + a two-body 3MF
           (h = 0.15 mm needs > 6 GB RAM; use h = 0.2 mm on a smaller machine)
finish_prints.py then writes the slicer copy (1.5 M-face 3MF), the light CAD mesh and mesh_info.json."""
import sys, time, json, gc
import export_print as ep

P = json.load(open("deliver/05_cad_print/display_model_params.json"))
OUT = "deliver/05_cad_print/"
steps = sys.argv[1:] or ["cutaway", "demo"]
t = time.time()
if "cutaway" in steps:
    F, grid = ep.sample_full(P, 0.25e-3, cut=0.0, y_min=0.0)
    m, n_raw = ep.slab_mesh_decimated(F, grid, slab=80, ratio=0.09)
    del F; gc.collect()
    m.export(OUT + "HXv2_display_cutaway_1to1.stl")
    print("cutaway", dict(raw=n_raw, faces=len(m.faces), watertight=bool(m.is_watertight)),
          "%.0fs" % (time.time() - t), flush=True)
    del m; gc.collect()
if "demo" in steps:
    info = ep.demonstrator(P["kind"], 2 * P["a"], P["cA"], P["cB"], ncell=(4, 4, 3), h=0.15e-3,
                           path_base=OUT + "HXv2_lattice_demonstrator_2to1", target_faces=600_000)
    print("demonstrator", info, "%.0fs" % (time.time() - t), flush=True)
print("PRINTS DONE")
