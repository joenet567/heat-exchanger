# Print notes — HX-v2 models (Bambu Lab X2D, 0.4 mm nozzle)

Showcase pieces. PETG conducts ~75× less heat than 316L, and 0.5 mm lattice walls will not be watertight from a
0.4 mm nozzle, so these are not working heat exchangers.

| File | What | Notes |
|---|---|---|
| `HXv2_display_cutaway_1to1.3mf` | Half-section display model: true 1:1 lattice (5.5 mm cell, 0.5 mm walls), Ø75 mm core shortened to 120 mm; 109 × 47 × 232 mm | 1.5 M faces, single watertight solid. Print **cut face down** on the bed: no supports, the gyroid is self-supporting. PETG, 0.12–0.16 mm layers, 2 walls, slow outer wall for the lattice. |
| `HXv2_display_cutaway_1to1_LIGHT_for_CAD.stl` | Same model decimated to 400k faces | watertight; for Fusion/SolidWorks import or renders, not for printing (decimation thickens the thin walls slightly). |
| `HXv2_lattice_demonstrator_2to1_two_colour.3mf` | 2:1 block of the lattice (44 × 44 × 33 mm). The dividing wall is split at its mid-surface into two bodies: red = the face wetted by the wastewater, blue = the face wetted by the clean water | Assign the two filaments per object in Bambu Studio (AMS) and print both bodies together as one part. Every red-lined channel is wastewater, every blue-lined channel is clean water: the two streams interpenetrate everywhere without ever meeting. |
| `HXv2_lattice_demonstrator_2to1_hot_side_red.stl`, `..._cold_side_blue.stl` | The two demonstrator bodies as separate STLs | For other slicers. |

The cut-away 3MF is decimated from the 3.4 M-face original to keep it under 30 MB (volume change +0.04 %, still
one watertight solid). Rebuild the full-resolution meshes with `python3 make_prints.py` (needs ~4 GB RAM) after
changing `display_model_params.json`.

If a working polymer version is ever wanted (resin print, pressure-tested), the display-length core would transfer
about 2.4 kW at the design flows (ε 0.29), roughly twice the TD360 rig's 1.2–1.3 kW.
