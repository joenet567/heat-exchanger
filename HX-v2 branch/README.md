# HX-v2 branch — printed gyroid heat exchanger for the 41057 mini-project

Started as a **separate design branch**; **merged into the main project on 17 Oct 2026**. In the parent folder,
`HX_Report.tex`/`.pdf`, `hx_sim.py` and `HX_Analytical_Model_v5.xlsx` now carry HX-v2 as the enhanced design, with the
D3 hairpin as the benchmark and the coil removed (pre-merge originals in `archive_pre_HXv2_merge`; workbook v4 untouched).
Same duty and water-property table as D3, so every number is directly comparable.

**Design basis:** wastewater 4 L/min at 60 °C, clean water 3 L/min at 20 °C, counter flow (Q_max = 8.35 kW).

## Result

| | D3 hairpin | D3 coil (low–high) | Chevron PHE, same size | **HX-v2** |
|---|---|---|---|---|
| Envelope | 6.32 L | 5.14 L | 2.22 L | **2.52 L** |
| Effectiveness | 0.657 | 0.680–0.740 | 0.901 | **0.924** (expected 0.946) |
| Heat recovered | 5.49 kW | 5.68–6.19 kW | 7.53 kW | **7.72 kW** (expected 7.90) |
| Wastewater out | 40.0 °C | 37.4–39.3 °C | 32.5 °C | **31.8 °C** |
| Δp hot / cold | 4.95 / 75.70 kPa | 6.24 / 119.68–122.76 kPa | 1.22 / 0.82 kPa | **0.43 / 0.79 kPa** |
| Pumping | 4.1 W | 6.4–6.6 W | 0.122 W | **0.068 W** |
| Fouled ε | 0.440 | 0.450–0.485 | 0.771 | **0.815** |

**HX-v2** = gyroid TPMS cartridge, 316L laser powder-bed fusion: core Ø75 × 280 mm, cell 5.5 mm,
porosity 0.40 (wastewater) / 0.25 (clean), 2 mm wastewater throats, 0.5 mm walls, 5.4 kg.
Sized only for the D3 duty it needs a core of just 80 mm (1.13 L).

**Honest take:** decisively better than the hairpin and coil (+41 % heat, ~1/61 of the pumping power, half
the coil's size). Only 0.02 ahead in ε of an off-the-shelf chevron plate exchanger of the same size, which is far
cheaper. The design is limited by the fouling throat and the printable wall, not by pressure drop.

## Folder map

| Folder | Contents |
|---|---|
| `01_literature/` | Web literature review with sources |
| `02_models/` | Python: thermal-hydraulic library, sweeps, selection, header model, CFD drivers, geometry and print-mesh code; `build_hx_v5.py` (main workbook v5) and `make_fusion_lattice.py` (Fusion lattice pieces) |
| `03_cfd/` | CFD summary (method, validation, grid study, transient runs, correlations) and result JSON |
| `04_design/` | Design specification and design parameters (JSON) |
| `05_cad_print/` | Print meshes (STL/3MF), print notes, and `fusion_lattice/` (the full-core lattice as 8 STL pieces for the Fusion model) |
| `06_report/` | Branch report (PDF + LaTeX) and an optional drop-in section for the main report |
| `figures/` | All figures and renders |
| `results/` | Final results and sweep data (JSON) |

## Fusion model

`HX-v2 Gyroid Cartridge` in the Fusion project *Heat Exchanger*: component **Housing (316L, LPBF)** is one solid body
(shell, ring manifolds, cone plenums, spigots, radial cold ports; Ø94 × 392.5 mm) and exports to STEP. Component
**Gyroid lattice core** holds the lattice as 8 mesh bodies imported from `05_cad_print/fusion_lattice/` (same frame:
z = 0 at the bottom of the hot-outlet spigot, mm). STEP does not carry mesh bodies, so a STEP export contains the
housing only; bring the lattice into SolidWorks from the STL pieces (or the LIGHT cut-away STL) if a figure needs it.

## Reproduce

```
python3 run_final.py      # correlations -> sweeps -> selection -> evaluation -> figures -> results/final_results.json
python3 make_report.py    # report, spec, README from the results
python3 make_prints.py    # print meshes (needs ~4 GB RAM)
python3 make_fusion_lattice.py   # full-core lattice as 8 STL pieces for the Fusion model (~2 min per piece)
python3 build_hx_v5.py HX_Analytical_Model_v4.xlsx HX_Analytical_Model_v5.xlsx   # main workbook v5 (then recalculate)
```
CFD cases: `cfd_validate.py`, `cfd_tpms.py <kind> <phi> <N> <Res> <Prs>`, `run_transient.py` (OpenFOAM v1912).
Python 3 with numpy, scipy, matplotlib, scikit-image, trimesh, pymeshlab, fast-simplification, ht/fluids.
The scripts expect their working layout: scripts in one folder, with `cfd/` (= `03_cfd/data`), `results/`
(= `results/`) and `deliver/` (= this folder) beside them.
