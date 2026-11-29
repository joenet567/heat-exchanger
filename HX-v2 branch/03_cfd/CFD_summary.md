# HX-v2 — unit-cell CFD summary

OpenFOAM v1912, voxel (staircase) meshes of one periodic cell of one TPMS labyrinth.

## Method

- Geometry: gyroid F = sin X cos Y + sin Y cos Z + sin Z cos X (X = 2πx/a); diamond analogous. Labyrinths
  A = {F > c_A}, B = {F < c_B}; porosity → level; area density, D_h = 4φ/S_v and throats from the exact level-set.
- Flow: steady laminar `simpleFoam` + `meanVelocityForce`, periodic (cyclic) in x, y, z.
- Heat: periodic H1 (Patankar, Liu & Sparrow 1977): T = γx + θ, `fixedJump` γa on the streamwise cyclic, walls T = γx;
  steady `scalarTransportFoam`. Nu from the energy balance on the exact geometry.
- Transient (Re ≥ 100): `pimpleFoam`, backward time, central differencing, Co ≤ 0.8, ~10 flow-through times,
  statistics from the second half. Heat on the time-mean flow (design, conservative) and on frozen snapshots
  (expected).

## Validation

| Case | f·Re | exact | Nu (H1) | exact |
|---|---|---|---|---|
| Parallel plates, 32 cells | 95.81 | 96 | 8.241 | 8.235 |
| Circular pipe, 16 cells across D | 60.29 | 64 | 4.415 | 4.364 |
| Circular pipe, 32 | 63.33 | 64 | 4.378 | 4.364 |
| Circular pipe, 64 | 64.01 | 64 | 4.368 | 4.364 |

## Grid study (gyroid φ = 0.40, Re = 35)

| Cells per edge | fluid cells | f | Nu Pr 3 | Nu Pr 7 |
|---|---|---|---|---|
| 40 | 26k | 7.694 | 7.791 | 8.947 |
| 64 | 105k | 7.815 | 7.806 | 8.909 |
| 96 | 354k | 7.849 | 7.802 | 8.892 |

64³ → 96³: f +0.4 %, Nu -0.1 % (Pr 3), -0.2 % (Pr 7).

## Results

Steady, φ = 0.40 (64³): see the report, Table 3. Onset of unsteadiness between Re 60 and 100.

Transient gyroid φ = 0.40:

| Re | f | CoV(dp/dx) | Nu mean flow Pr 3 / 7 | Nu snapshots Pr 3 / 7 |
|---|---|---|---|---|
| 100 | 4.44 | 5.5 % | 13.4 / 15.9 | 13.7 / 16.7 |
| 150 | 4.40 | 7.0 % | 13.8 / 16.5 | 16.1 / 20.5 |
| 300 | 3.62 | 9.5 % | 17.2 / 20.6 | 23.6 / 27.9 |

Diamond vs gyroid at equal Re (steady, φ = 0.40, Re 10–60, Pr 3–7): Nu +22–41 % at Re 10, +6–16 % at Re 60 (advantage shrinks with Re); f +6 % at Re 10, −11–16 % at Re 35–60. Per metre at equal cell size the diamond pressure gradient is still higher (smaller D_h).

Composite fits (gyroid, φ = 0.40, Re 10–300, Pr 3–7), for reference (rating uses monotone interpolation of the points):
f = C1/Re + C2·Re^m with C1, C2, m = 166.6, 2.586, 0.0324; Nu = [Nu0³ + (C·Re^m·Pr^n)³]^(1/3) with Nu0, C, m, n = 3.939, 1.381, 0.4253, 0.1746.
Max error 6 % (f), 14 % (Nu).

## Limitations

- Transient statistics: Re 150 window 1 → 2 changed f by ~25 %, Nu by ~5 %.
- Transient runs at 48³ (Re 100, 300) and 64³ (Re 150); grid study only in the steady range.
- Smooth walls (as-printed roughness raises f and Nu), fully developed periodic flow (no entrance effects).
- Diamond transient data not run; porosity range 0.30–0.50.

## Files

In `data/` (the scripts' `cfd/` folder): `validation/*.json`, `tpms/<kind>_phi<φ>_N<n>.json` (steady),
`tpms/transient_gyroid_phi0.40_N48.json` (Re 100, 300), `tpms/test_transient/transient_result*.json` (Re 150, both
averaging windows), `tpms_corr_final.json` (design correlation), `tpms_corr_expected.json`, and the geometry tables
`geom_tables_*.json`, `sheet_table_*.json`, `throat_table.json`.
Scripts (in `02_models/`): `voxfoam.py`, `tpms.py`, `cfd_validate.py`, `cfd_tpms.py`, `run_transient.py`, `transient_post.py`,
`fit_tpms.py`, `final_corr.py`.
