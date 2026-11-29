# SolidWorks Flow Simulation: setup guide for the 41057 HX mini-project

This guide covers the rubric items "3-D SolidWorks model", "proper computational mesh", "details of the computational model" and "compared with experimental measurement".

It sets up two runs:

| Run | What | Why |
|---|---|---|
| **A: Rig C4** (priority) | TD360a, both 0.29 m sections and the real side ports, S1b test C4 (counter flow) | Gives a direct comparison with the measured outlets. It may also explain the ×2.4 annulus enhancement. |
| **B: D3 leg 1** | One straight 829 mm leg of the design, with a 1 mm annulus | Checks the design against the analytical and 1-D models. |

Do Run A first and do it properly, with all three meshes. Run B can use the same workflow.

---

## Run A: Rig C4

### A1. Geometry (SolidWorks part or assembly)

Measure the real rig if you can, or take dimensions from the TecQuipment datasheet or photos. Anything marked **[measure]** is a guess.

- **Inner tube:** stainless steel, ID 10 mm, OD 12 mm. Make it slightly longer than the heated length so the hot inlet and outlet stubs stick out.
- **Shell:** ID 20 mm. Wall thickness to about 30 mm OD **[measure]**. Material: acrylic.
- **Heated length:** two sections of 0.29 m (total 0.58 m, so 0.02 m² mean area).
- **Joint between the sections [measure]:** model it as a short gap or coupling where the cold water crosses over. The re-mixing here is one candidate for the enhancement, so don't simplify it away.
- **Cold side ports:** radial, at each end of each section, about 8 mm bore **[measure]**. Model them as short stubs. Port jets are the main suspect for the 2.4× h_o, so this is the detail that matters most.
- **Symmetry (optional, halves the cell count):** if all ports lie in one plane, cut the model in half along that plane and apply a symmetry condition.

### A2. Flow Simulation wizard

1. **Tools → Flow Simulation → Wizard.**
2. **Units:** SI, with temperature in °C.
3. **Analysis type:** *Internal*. Tick **Heat conduction in solids**. Untick *Exclude cavities without flow conditions*.
4. **Fluid:** Water. Flow type: **Laminar and Turbulent** (the default).
   - Justification for the report: tube Re_h ≈ 15 000 (turbulent), annulus Re_c ≈ 2 000 (laminar or transitional). Flow Simulation's k-ε model with two-scale wall functions switches between laminar and turbulent per cell.
5. **Solid default:** Stainless steel (AISI 304, k ≈ 15 W/m·K). Assign **Acrylic** to the shell afterwards (Solid Materials → right-click → Insert).
6. **Wall conditions:** for the outer shell surface, use *Heat transfer coefficient* 5–10 W/m²K to 21.8 °C ambient. Or use *adiabatic* and say so; the difference is under 1 W, which you can check.
7. **Initial conditions:** 101 325 Pa, 40 °C.

### A3. Lids and boundary conditions

Use **Tools → Flow Simulation → Tools → Create Lids** on the 4 open ends: hot in and out, cold in and out.

| Lid | Condition | Value (S1b C4) |
|---|---|---|
| Hot inlet | Inlet volume flow, **fully developed** profile | 3.68 L/min = **6.133 × 10⁻⁵ m³/s**, **59.3 °C** |
| Hot outlet | Environment pressure | 101 325 Pa |
| Cold inlet (counter flow: the end where the hot water leaves) | Inlet volume flow, fully developed | 2.94 L/min = **4.900 × 10⁻⁵ m³/s**, **18.9 °C** |
| Cold outlet | Environment pressure | 101 325 Pa |

With symmetry, halve both flow rates.

### A4. Goals (these become your results table)

- **Surface goals:** *Bulk Av Temperature* on both outlet lids. *Total Pressure* (average) on both inlet lids, which gives Δp.
- **Surface goal:** *Heat Transfer Rate* on the inner tube's outer surface. This is Q and should match ṁc_pΔT.
- **Equation goal (optional):** Q_h = ṁ_h·c_p·(T_in − T_out). It gives a quick energy-balance check.
- Set calculation control to **finish when all goals have converged**, with at least 2–3 travels.

### A5. Mesh: three levels for the independence study

Flow Simulation uses a Cartesian mesh, so the thin annulus is the hard part. Use a **global mesh** plus a **local mesh** on the annulus fluid region.

The local mesh: Insert → Local Mesh → select the annulus fluid region (or a dummy part body for it, disabled in Component Control). Tick **Refine fluid cells**, **Channels** and **Solid/fluid interface**.

| Mesh | Global level | Local: characteristic cells across channel | Local: max channel refinement level | Expected cells |
|---|---|---|---|---|
| Coarse | 3 | 4 | 3 | ~0.3 M |
| Medium | 4 | 6 | 4 | ~0.8 M |
| Fine | 5 | 9 | 5 | ~2 M |

Global settings for all three: **Minimum gap size = 4 mm** (the annulus gap) and **Minimum wall thickness = 1 mm** (the tube wall). These two settings stop the mesher skipping the gap.

**Check before solving:** Run → *Mesh only*, then look at a cut plot of the mesh across the annulus. You need **at least 4 cells across the 4 mm gap** on the coarse mesh and 8 or more on the fine mesh. Screenshot each one; these are your mesh images for the report.

Record from *Mesh info*: total cells, fluid cells, solid cells, and partial cells.

### A6. What to export for the report

1. **Mesh figure:** an overall view plus a zoomed cross-section at a port, showing the cells in the gap.
2. **Mesh-independence table:**

| Mesh | Cells | T_h,out (°C) | T_c,out (°C) | Q (W) | Δp_c (Pa) |
|---|---|---|---|---|---|
| Coarse | | | | | |
| Medium | | | | | |
| Fine | | | | | |

The independence criterion: medium to fine changes T_out by less than about 0.1 K and Q by less than 2%.

3. **Comparison with the other methods (S1b C4):**

| | Analytical | 1-D numerical | 1-D ×2.4 | **CFD (fine)** | Measured |
|---|---|---|---|---|---|
| T_h,out (°C) | 56.51 | 56.51 | 54.60 | | **54.9** |
| T_c,out (°C) | 22.34 | 22.34 | 24.69 | | **24.9** |
| Q (W) | 704 | 705 | 1185 | | **1169** |

4. **Cut plots:** temperature and velocity on a longitudinal section through the ports, plus a cross-section near a cold port. Look for jets hitting the inner tube and swirl or re-mixing at the joint. These visuals are what explain the enhancement.
5. **h_o from CFD:** take Q from CFD, then back out U = Q/(A·ΔT_lm). Subtract the tube-side and wall resistances (same method as the report) to get the CFD h_o. Divide by the correlation h_o. If CFD lands around 2, you've explained the lab result. If CFD stays near 1×, the enhancement comes from something not modelled (thermocouple placement, a larger true area, flow-meter bias). Either result is good critical analysis.

---

## Run B: D3 leg 1 (design check)

Model one straight leg, the hottest one, at the hot-inlet end.

- **Geometry:** inner tube ID 10 / OD 12 mm, shell ID 14 mm (1 mm gap), length **829 mm**. Add short header stubs with 8 mm side ports to match the CAD, or use plain annular inlets if the mesh gets too heavy. State which you used.
- **Boundary conditions:** counter flow. The inlet temperatures come from the 1-D model profile at the ends of leg 1:

| Lid | Condition | Value |
|---|---|---|
| Hot inlet (x = 0) | Volume flow, fully developed | 4 L/min = 6.667 × 10⁻⁵ m³/s, **60.0 °C** |
| Cold inlet (x = 0.829 m) | Volume flow, fully developed | 3 L/min = 5.000 × 10⁻⁵ m³/s, **41.36 °C** |
| Both outlets | Environment pressure | 101 325 Pa |

- **Expected (1-D model):** hot out **56.24 °C**, cold out **46.30 °C**.
- **Mesh:** same method, but set **Minimum gap size = 1 mm**. Channel cells 4 / 6 / 9 across the 1 mm gap means very fine cells (about 0.1–0.25 mm). If the cell count explodes, use symmetry or a 90° sector, or drop the side ports.
- **Flow regime:** annulus Re ≈ 3 000 (transitional) and tube Re ≈ 15 000. Note in the report that transitional flow is the hardest case for any CFD turbulence model.
- **Report:** the CFD leg outlets against the 1-D values above, plus Δp per leg multiplied by 5 against the 74 kPa analytical value.

---

## Text the report will need (Section 5, "details of the computational model")

Write one short paragraph covering:

- **Solver:** SolidWorks Flow Simulation (finite volume, Cartesian mesh with immersed partial cells).
- **Equations:** steady Navier–Stokes plus energy, conjugate heat transfer through the tube wall.
- **Turbulence:** k-ε with two-scale wall functions, which switches to laminar where Re is low. Justify this from Re.
- **Boundary conditions:** as in the tables above.
- **Materials:** water with temperature-dependent properties from the Flow Simulation library; stainless steel at k = 15 W/m·K; acrylic.
- **Convergence:** all goals converged, plus an energy-balance check (Q_h vs Q_c within x%).
- **Assumptions:** steady state; outer wall adiabatic or h = 5–10 W/m²K; dimensions from the datasheet where not measured.

Send me the goal values, cell counts and screenshots when the runs are done, and I'll put the CFD tables, figures and discussion into the report.
