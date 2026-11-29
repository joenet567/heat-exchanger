# Water-to-water heat exchanger design: double-pipe baseline and 3D-printed gyroid cartridge

University coursework project for UTS 41057 Thermofluids A (Spring 2026, Group 8). It is not a commercial or published design.

The goal is to design a water-to-water heat exchanger that recovers heat from 60 C industrial wastewater (4 L/min) with 3 L/min of 20 C clean water. The project has four parts: lab tests on a TecQuipment TD360a concentric-tube rig, a correlation-based analytical model, a 1-D numerical model with CAD for a double-pipe hairpin baseline (D3), and an enhanced design (HX-v2) based on a 3D-printed gyroid-lattice cartridge, sized with unit-cell CFD (OpenFOAM).

Main report: [HX_Report.pdf](HX_Report.pdf) (source: [HX_Report.tex](HX_Report.tex)). The report is a draft (see Status and limitations).

## Headline findings

All numbers come from [HX_Report.tex](HX_Report.tex), [validation_report.md](validation_report.md) and the output of [hx_sim.py](hx_sim.py).

**Lab rig (16 conditions, two sessions, parallel and counter flow)**
- Measured overall coefficients were 1140 to 1970 W/(m^2 K). The two sessions agree to a median of 4%.
- The analytical model under-predicted U by 43% in every test. If the tube-side correlation is exact, the annulus coefficient is 2.4 +/- 0.2 times the textbook value.
- At the rig's NTU of about 0.1, parallel and counter flow performed alike (within +/-8%, no consistent winner).

**Baseline design D3 (hairpin, 1 mm annulus, counter flow)**
- Duty: cool 4 L/min of wastewater from 60 to 40 C with 3 L/min of 20 C water. Q = 5.5 kW, cold outlet 46.5 C.
- Required length is 4.43 m (analytical). The 1-D numerical model gives 4.45 m (0.5% difference). The CAD layout is 4.46 m.
- Cold-side pressure drop is about 77 kPa including minor losses.
- Counter flow is required. Parallel flow cannot cool below 42.8 C.

**Enhanced design HX-v2 (gyroid-lattice cartridge, 316L laser powder-bed fusion, 75 mm x 280 mm core)**

| Quantity (numerical model, same duty) | D3 hairpin | HX-v2 |
|---|---|---|
| Heat recovered Q | 5.49 kW | 7.72 kW |
| Effectiveness | 0.657 | 0.924 |
| Outlet temperatures (wastewater / clean water) | 40.0 / 46.3 C | 31.8 / 57.0 C |
| Pressure drop hot / cold | 5.5 / 76.6 kPa | 0.43 / 0.79 kPa |
| Pumping power | 4.2 W | 0.07 W |
| Envelope volume | 6.32 L | 2.52 L |
| Effectiveness with fouling | 0.44 | 0.82 |

The analytical and numerical models agree to 0.1% for HX-v2. A core of about 77 mm would meet the D3 duty alone. A chevron plate exchanger of the same size reaches an effectiveness of 0.90, so the HX-v2 gain over a plate exchanger is mainly compactness and pumping power (see [HX-v2 branch/README.md](HX-v2%20branch/README.md)).

**Validation of the Python model against the Excel workbook** ([validation_report.md](validation_report.md))
- Rig cases: all 48 tests match within 0.04% in Q (median 0.01%) and 0.004 K in outlet temperature.
- Design cases D0 to D4: Q agrees within 0.8% except D1, which differs by 3.4%. Its annulus Re of 2304 is on the laminar-transition boundary.

## Figures

Overall coefficient U, measured against the analytical model (all 16 tests):

![Measured and modelled overall coefficient for the 16 rig tests](labdata_all.png)

1-D model temperature profiles for D3 (counter and parallel flow), HX-v2 against D3, and the rig at the C4 test condition:

![Temperature profiles from hx_sim.py](hx_sim.png)

Unit-cell CFD results for the gyroid lattice:

![Unit-cell CFD of the gyroid labyrinth](fig_gyroid_cfd.png)

## Repository layout

| Path | Content |
|---|---|
| [HX_Report.tex](HX_Report.tex), [HX_Report.pdf](HX_Report.pdf) | Main report. The `.tex` file needs the `fig_*.png`, `hx_sim.png` and `labdata_all.png` files in the same folder. |
| [hx_sim.py](hx_sim.py), [hx_sim.png](hx_sim.png) | 1-D steady conjugate model (RK4 marching) of D3, the lab rig and HX-v2, and its output figure. |
| [labdata_all.py](labdata_all.py), [labdata_all.png](labdata_all.png) | The three signed lab datasheet sets (S1a, S1b, S2) and the U comparison figure. |
| `HX_Analytical_Model_v4.xlsx`, `_v5.xlsx`, `_v6.xlsx` | Analytical model workbooks (sheets: Inputs, Lab_Data, Results, Rig_Model, Lab_Reduction, Design_Sizing, Validation, Props). v5 and v6 add the HXv2_Gyroid and Lattice_CFD sheets. v6 applies one minor-loss rule shared with `hx_sim.py`. |
| [validation_report.md](validation_report.md) | Comparison of `hx_sim.py` with the v4 workbook. |
| `fig_gyroid_cfd.png`, `fig_gyroid_split.png`, `fig_hxv2_flow.png`, `fig_hxv2_header.png`, `fig_hxv2_section.png` | Report figures for the gyroid lattice and HX-v2. |
| `HX-D3 *.step`, `HX-D3 *.SLDPRT`, `P3 - Bend 2 + legs 2-3.3mf` | CAD of the D3 hairpin (baseline), the coil concept, and the printed pipe segments (`P1` to `P6`) and couplings (`J1` to `J5`). |
| `HX-v2 *.step`, `.stl`, `.3mf` (repository root) | HX-v2 gyroid cartridge CAD and print files (STEP, STL, 3MF). |
| [Gyroid_Gen.m](Gyroid_Gen.m) | MATLAB script that generates the gyroid mesh (see Not in the repo). |
| [CFD_Setup_Guide.md](CFD_Setup_Guide.md) | Setup guide for the SolidWorks Flow Simulation runs (rig C4 and D3 leg 1). |
| [SolidWorks_HXv2_Cartridge_Guide.md](SolidWorks_HXv2_Cartridge_Guide.md), [.pdf](SolidWorks_HXv2_Cartridge_Guide.pdf) | Guide for building the HX-v2 cartridge in SolidWorks. |
| [HX-v2 branch/](HX-v2%20branch/README.md) | HX-v2 design branch, merged into the main project on 17 Oct 2026. Sub-folders below. |
| `archive_pre_*/` | Earlier snapshots of the report (`archive_pre_HXv2_merge` and `archive_pre_review_fixes` also hold `hx_sim.py` and `hx_sim.png`). |

HX-v2 branch sub-folders:

| Path | Content |
|---|---|
| [HX-v2 branch/01_literature/](HX-v2%20branch/01_literature/literature_review.md) | Literature review on TPMS heat exchangers. |
| [HX-v2 branch/02_models/](HX-v2%20branch/02_models/) | Python models and generators: correlations, design sweep and selection, lattice geometry, CFD drivers, figure and report generation, print-mesh export, shell scripts for the CFD campaign. |
| [HX-v2 branch/03_cfd/](HX-v2%20branch/03_cfd/CFD_summary.md) | Unit-cell CFD summary and result data (JSON): gyroid and diamond lattices, validation cases. |
| [HX-v2 branch/04_design/](HX-v2%20branch/04_design/HXv2_design_spec.md) | HX-v2 design specification and parameters. |
| [HX-v2 branch/05_cad_print/](HX-v2%20branch/05_cad_print/PRINT_NOTES.md) | Print meshes (STL, 3MF): display cut-away, lattice demonstrator, exact-lattice segments, quarter print, Fusion lattice pieces. Includes generator scripts and print notes. |
| [HX-v2 branch/06_report/](HX-v2%20branch/06_report/HXv2_branch_report.pdf) | Branch report (generated PDF and `.tex`) and the section merged into the main report. |
| [HX-v2 branch/07_flow_viz/](HX-v2%20branch/07_flow_viz/README.md) | Offline 3D flow viewer (`HXv2_flow_viewer.html`) and the scripts that build it. |
| [HX-v2 branch/figures/](HX-v2%20branch/figures/) | Branch report figures. |
| [HX-v2 branch/results/](HX-v2%20branch/results/) | Design sweep results and final profiles (JSON, log). |

## How to run

Python 3 is required.

```
pip install "numpy>=2.0" matplotlib
```

NumPy 2.0 or later is required because `hx_sim.py` uses `numpy.trapezoid`.

**Numerical model**

```
python hx_sim.py
```

The script solves D3 (counter and parallel flow), the rig at the C4 condition (with and without the 2.4 annulus factor) and HX-v2. It prints a summary and the grid study, writes `hx_sim.png` next to the script, and checks the energy balance with asserts (the last output line is `all asserts passed`). It needs no input files. The water properties are stored in the script (copied from the `Props` sheet of the workbook). Add `--show` to open the plot window. The script prints a warning that the clean-water porosity of 0.25 is clamped to the fitted CFD range of 0.30 to 0.50. This is expected.

**Lab data and figure**

```
python labdata_all.py
```

The script holds the three datasheet sets in the `S1a`, `S1b` and `S2` dictionaries, and plots the measured and modelled U for the 16 tests to `labdata_all.png`. It then calls `plt.show()`. On a machine without a display, set `MPLBACKEND=Agg`. The U values for the plot are copied from `HX_Report.tex`, not computed from the datasheets.

**HX-v2 branch scripts**

The scripts in `HX-v2 branch/02_models/` also need `scipy`, `scikit-image` and `openpyxl`. Some also need `trimesh`, `pymeshlab`, `numba` or `ht`. The CFD cases need OpenFOAM v1912. See [HX-v2 branch/README.md](HX-v2%20branch/README.md) for the run order. Several scripts have fixed paths of the form `/home/claude/hxv2/...` (the machine where they ran). Change these paths before you run the scripts.

## Build the report

Use a LaTeX distribution with `pdflatex` (for example TeX Live or MiKTeX). The packages are `amsmath`, `siunitx`, `booktabs`, `pgfplots`, `subcaption`, `hyperref` and the standard ones listed at the top of `HX_Report.tex`.

```
pdflatex HX_Report.tex
pdflatex HX_Report.tex
```

Run it twice to resolve the cross-references. The bibliography is inside the `.tex` file, so BibTeX is not needed. The branch report is built the same way in `HX-v2 branch/06_report/`. It is generated by `make_report.py`, so edit the scripts and not the `.tex` file.

## Not in the repo

Two meshes exceed GitHub's 100 MB file limit and are git-ignored. Regenerate them locally:
- `Gyroid_structure.stl` from `Gyroid_Gen.m`
- `HX-v2 branch/05_cad_print/HXv2_exact_slice.stl` from `make_exact_gyroid_slice.m`

The lab handout PDFs and the datasheet photos that `labdata_all.py` cites are also not in the repo.

## Status and limitations

- This is a student coursework project. `HX_Report.tex` is a draft: it has red placeholders for the submission date, a SolidWorks figure and a photo of the printed models.
- The HX-v2 results come from models and unit-cell CFD only. No metal prototype was built or tested. The printed models (PETG and TPU) are display pieces, not working heat exchangers.
- The 2.4 annulus factor was inferred from the same rig tests it is used to check. It is a consistency check, not a validation. It is not applied to the D3 sizing.
- The D3 and HX-v2 numbers are not measured. The rig data cover a 4 mm annulus only, not the 1 mm gap of D3.
- The lab thermocouple readings have large relative uncertainty at low temperature differences (over 50% in Q at 30 C inlet).
- The Python model and the Excel workbook agree closely for the rig, and within a few percent for the design cases (see the validation report).

## License

MIT, see [LICENSE](LICENSE).

The licence covers the code (Python, MATLAB scripts). The report, CAD files and print files are university coursework (UTS 41057) and are not licensed for reuse.
