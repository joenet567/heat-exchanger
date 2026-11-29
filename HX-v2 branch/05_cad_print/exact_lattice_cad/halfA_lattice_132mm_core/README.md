# HX-v2 exact lattice for the half-A display model (132 mm core)

Same design equation as the full lattice (`../make_cad_lattice.py`, `make_exact_gyroid_slice.m`): gyroid sheet,
a = 5.5 mm cells at 1:1, wastewater channels 0.40 / clean-water channels 0.25 / wall 0.35, with both header zones
and their skins. Only the core is shorter (132 mm instead of 280 mm), to match the half-A print housing.

| File | Print | Height | z in half-A housing |
|---|---|---|---|
| HXv2_halfA_lattice_header_bottom.stl | 1 | 18.75 mm | 37.5 - 56.25 |
| HXv2_halfA_lattice_core_segment_22mm.stl | 6 | 22 mm (4 cells) | 56.25 - 188.25 |
| HXv2_halfA_lattice_header_top.stl | 1 | 18.75 mm | 188.25 - 207.0 |

Stacked height 169.5 mm. Diameter 74.6 mm (0.2 mm radial clearance in the 75 mm bore).
Each file is in the housing frame (z = 0 at the bottom of the hot-outlet spigot), so it drops into the Fusion
half-A model at the origin; slicers put it on the plate anyway.

Stack order (bottom to top): header_bottom, 6 x core segment, header_top. The headers are not symmetric:
the bottom header's skin end faces the bottom cone, the top header's skin end faces the top cone.

Checks: each part watertight, one piece (floating slivers removed); surfaces within 0.01 mm (mean) of the
design surface on both sides of every joint, so the walls and channels line up through the stack; both
channel networks continuous end to end with no contact between them (connectivity.py).
Resin volume about 266 cm3 in total (31.5 + 6 x 33.8 + 31.3).

Regenerate: python3 make_halfA_lattice.py <header_bottom|core_segment_22mm|header_top>
