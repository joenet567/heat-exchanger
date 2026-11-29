# SolidWorks guide: HX-v2 gyroid cartridge

Group 8, 41057 heat exchanger mini-project. This guide builds the HX-v2 housing in SolidWorks so it matches the Fusion model and the report exactly, then adds the gyroid lattice for figures.

**What it is:** a printed 316L cartridge. A gyroid lattice core (Ø75 × 280 mm, plus an 18.75 mm header zone at each end) sits inside a thin shell.

- **Wastewater (hot):** enters and leaves axially, through cone plenums and spigots at the two ends.
- **Clean water (cold):** enters and leaves sideways, through a ring manifold and a radial port at each end.
- The two streams run in counter flow along the core.

---

## 0. Setup

- **Units:** MMGS (mm, g, s).
- **Axis:** the cartridge axis is the **Z axis**, origin at the **bottom face of the hot-outlet spigot**. Use these coordinates so the lattice STL files and the Fusion STEP drop straight in.
  - Sketch every revolve on the **Top Plane** (XZ), with a construction centreline along the Z axis.
  - In the tables below, **r = X** (radius) and **z = Z** (height).
- **Global variables (optional):** Tools → Equations, so you can resize later:

| Name | Value | Meaning |
|---|---|---|
| D_core | 75 | lattice core / shell bore diameter |
| L_core | 280 | heat-transfer length |
| L_hdr | 18.75 | header zone at each end |
| L_plenum | 22.5 | cone plenum height |
| t_shell | 1.5 | wall thickness |
| ring_w | 8 | ring manifold radial width |
| d_port | 15 | port bore (all four ports) |
| t_port | 2 | port tube wall |
| L_port | 15 | spigot / port tube length |

Key heights (z, mm):

| z | What |
|---|---|
| 0 → 15 | hot-outlet spigot |
| 15 → 37.5 | bottom cone plenum |
| 37.5 → 56.25 | bottom header zone (inside the bottom ring manifold) |
| 56.25 → 336.25 | core (280 mm) |
| 336.25 → 355 | top header zone (inside the top ring manifold) |
| 355 → 377.5 | top cone plenum |
| 377.5 → 392.5 | hot-inlet spigot |

Overall size: 109 × 94 × 392.5 mm (x from −47 to +62 because of the side ports).

---

## 1. Housing part (one part, several merged features)

Each feature is a closed sketch on the Top Plane, revolved 360° about the Z centreline, with **Merge result** ticked. Coordinates are (r, z) corners in mm, in order.

### 1.1 Shell over the core — Revolve
Rectangle: (37.5, 56.25) → (39.0, 56.25) → (39.0, 336.25) → (37.5, 336.25)

### 1.2 Bottom ring manifold (cold in) — Revolve
A "C" shape that is open on the inside, so the cavity faces the lattice:
(37.5, 36.0) → (47.0, 36.0) → (47.0, 57.75) → (37.5, 57.75) → (37.5, 56.25) → (45.5, 56.25) → (45.5, 37.5) → (37.5, 37.5) → back to (37.5, 36.0)

- **Cavity:** r 37.5–45.5 (8 mm wide), z 37.5–56.25 (the full header zone).
- **Walls:** 1.5 mm floor, roof and outer wall.
- There is **no inner wall**. The lattice's header skin is the inner wall: it only lets the clean-water channels open into the ring.

### 1.3 Top ring manifold (cold out) — Revolve
(37.5, 334.75) → (47.0, 334.75) → (47.0, 356.5) → (37.5, 356.5) → (37.5, 355.0) → (45.5, 355.0) → (45.5, 336.25) → (37.5, 336.25) → back to (37.5, 334.75)

### 1.4 Bottom cone plenum (hot out) — Revolve
(7.5, 15.0) → (9.225, 15.0) → (39.225, 37.5) → (37.5, 37.5) → back to (7.5, 15.0)

- This takes the cone from the Ø15 spigot bore to the Ø75 lattice face over 22.5 mm.
- The 1.725 mm radial offset gives about a 1 mm wall measured square to the cone.

### 1.5 Top cone plenum (hot in) — Revolve
(37.5, 355.0) → (39.225, 355.0) → (9.225, 377.5) → (7.5, 377.5) → back to (37.5, 355.0)

### 1.6 Hot-outlet spigot — Revolve
Rectangle: (7.5, 0) → (9.5, 0) → (9.5, 15) → (7.5, 15)
(Ø15 bore, Ø19 outside, 15 mm long.)

### 1.7 Hot-inlet spigot — Revolve
Rectangle: (7.5, 377.5) → (9.5, 377.5) → (9.5, 392.5) → (7.5, 392.5)

### 1.8 Cold inlet port (bottom) — Extrude boss, then cut
1. **Reference plane:** parallel to the Right Plane (YZ), offset **46.25 mm** in +X.
2. **Tube:** sketch a circle, centre (Y = 0, Z = 46.875), Ø19. Extrude Boss **blind 15.75 mm** in +X, so the tube ends at x = 62.
3. **Bore:** on a second plane, Right Plane offset **41.5 mm** in +X, sketch a circle at the same centre, Ø15. Extrude Cut **blind 20.5 mm** in +X, through to x = 62.
   - The bore breaks into the ring cavity but must not reach the lattice zone (r < 37.5). That's why it starts at x = 41.5, inside the cavity.

### 1.9 Cold outlet port (top) — same as 1.8
Same as 1.8 with the circle centre at **Z = 345.625**.

### 1.10 Material
316L stainless steel. In SolidWorks pick "AISI 316L Stainless Steel" or the nearest match.

**Check:**

- Volume about **149 cm³**, mass about **1.19 kg** at 8 g/cm³.
- One solid body.
- Bounding box 109 × 94 × 392.5 mm.

---

## 2. Gyroid lattice (for figures)

SolidWorks can't model a gyroid as a solid, so the lattice goes in as an imported mesh.

### Option A: lattice-zone placeholder (quick, light)
New part, revolve rectangle (0, 37.5) → (37.5, 37.5) → (37.5, 355) → (0, 355). Name it "Gyroid lattice zone (Ø75 × 317.5)", give it a distinct colour and ~50% transparency. Use it in the assembly and section views, with the report renders showing the lattice itself.

### Option B: exact lattice mesh (looks best, heavier)

**Files** (in `HX-v2 branch\05_cad_print\exact_lattice_cad\`). This is the actual design geometry, with the same equation as the MATLAB print script:

- asymmetric wall (0.40 wastewater / 0.25 clean water);
- the header skins at both ends;
- full Ø75, fills the bore exactly.

Each file is **already in cartridge coordinates**, so no mates are needed:

- `HXv2_exact_lattice_header_bottom.stl`: z 37.5 → 56.25, 1 copy.
- `HXv2_exact_lattice_core_segment_22mm.stl`: z 56.25 → 78.25, 12 copies (pattern, 22 mm apart).
- `HXv2_exact_lattice_core_end_16mm.stl`: z 320.25 → 336.25, 1 copy.
- `HXv2_exact_lattice_header_top.stl`: z 336.25 → 355, 1 copy.

1. **Open each STL as a part.** File → Open → STL, then Options:
   - Import as **Graphics Body**.
   - Units **mm**.
   - Save each as a part (4 parts).
2. **Assemble at the origin.** In the assembly with the housing, Insert Component for each lattice part and just click the green tick (don't click in the window). That fixes the part at the assembly origin, and because the STL coordinates are absolute, every piece lands in the right place inside the housing.
3. **Stack the core.** Linear Component Pattern of the core segment along the cartridge axis (Z): **spacing 22 mm, 12 instances**. The last copy ends at z = 320.25, where the end piece starts.
   - If SolidWorks won't let you pick Z as the direction, add Insert → Reference Geometry → Axis at the intersection of the Top and Right planes, and use that.

Notes:

- **Size:** about 8.8 M triangles in total (600 k per core segment). If SolidWorks gets slow:
  - for the full view, suppress the pattern or use Option A;
  - for close-ups and section views, keep only the bottom header plus one or two segments.
- **Accuracy:** each mesh is within about 0.01 mm (mean) of the design surface, so the figure is the real design. Caption it e.g. "HX-v2 with the 316L gyroid lattice (design geometry)".
- The older symmetric MSLattice stack (`mslattice_stack\`) is superseded by these files.

---

## 3. Figures for the report

1. **Section view through the ports:** View → Display → Section View. Use the **Top Plane** (XZ); it cuts through both radial ports and the axis. With the lattice in place this shows the cone, the ring manifold and the header zone.
2. **Labelled assembly view:** isometric, with callouts:
   - hot in (top spigot) and hot out (bottom spigot);
   - cold in (bottom side port) and cold out (top side port);
   - "gyroid lattice core Ø75 × 280 mm";
   - "header zone 18.75 mm".
3. **Optional drawing sheet:** a side view with the overall dimensions (392.5 mm height, Ø94 ring manifolds, port positions z = 46.875 / 345.625) and a section A-A. That is a good "3-D SolidWorks model" figure for the rubric.

---

## 4. Shortcut: import the Fusion STEP

If time is short, Joe can export the housing from Fusion (File → Export → STEP). It opens in SolidWorks as an identical solid, with the same axis and origin. Building it natively with steps 1.1–1.10 takes about 30 minutes and shows it's genuine SolidWorks work for the rubric.
