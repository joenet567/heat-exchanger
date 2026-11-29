# HX-v2 branch — literature review (web research, 16 Oct 2026; references re-checked 17 Oct 2026)

Purpose: ground the HX-v2 design choice (beyond the D3 hairpin and the D3 helical coil) in published
results, and identify which correlations can be used and where our own CFD is needed.

## 1. What limits the current designs (double pipe and coil)

| Finding | Source | Consequence for HX-v2 |
|---|---|---|
| In double-pipe helical HXs the **annulus is the largest thermal resistance**. | Rennie & Raghavan (2006), *Applied Thermal Engineering* 26(11–12) | Same as our lab result: the cold annulus was ~70 % of the resistance. Curving the tube does not remove this bottleneck. |
| Coil curvature **enhances laminar/transitional annulus heat transfer but stabilises laminar flow, delaying transition** to higher Re; small effect when turbulent. | Naess (2008), HEFAT 2008, Univ. Pretoria repository hdl.handle.net/2263/42902 | Our 1 mm annulus at Re ≈ 3 300 sits in exactly this zone, so the coil's gain on the annulus is uncertain. We therefore bracket it (low/high bound). |
| Coil critical Re = 2300[1 + 8.6(d/D)^0.45]; laminar Nu = 3.66 + 0.08[1+0.8(d/D)^0.9]Re^m Pr^(1/3), m = 0.5 + 0.2903(d/D)^0.194 | Schmidt (1967) / Gnielinski (1986), VDI Heat Atlas G3; quoted in Mirgolbabaei et al. (2025) preprint, doi:10.20944/preprints202511.0868.v1 and pychemqt docs | Used for the coil tube side (and the optimistic annulus bound). |
| Laminar coil friction f_c/f_s = 1 + 0.033(log₁₀De)⁴; turbulent ξ = 0.3164Re^-0.25 + 0.03(d/D)^0.5 | Mishra & Gupta (1979); Gnielinski (1986) | Coil pressure-drop penalty. |

## 2. Compact alternatives

| Finding | Source |
|---|---|
| Chevron plate HX: Nu = 0.122 Pr^(1/3) [ξ Re² sin 2φ]^0.374 with Martin's ξ(Re, φ); validated Re 200–10 000, φ 0–80°. | Martin (1996), *Chem. Eng. Process.* 35, 301–310; VDI Heat Atlas (2010) N6. Implemented through C. Bell's MIT-licensed `ht`/`fluids` libraries (`Nu_plate_Martin`, `friction_plate_Martin_VDI`). |
| **Metal-AM gyroid TPMS HX vs a commercial brazed plate HX (liquid–liquid tests): U up to 4.4 % higher, friction factor up to 30.5 % lower, j/f^(1/3) ≈ 7 % higher; reaches fully turbulent flow at lower Reynolds numbers.** | J.E. Kim, J.S. Yun, G.H. Moon, S.H. Oh, K. Park & C.Y. Park (2026), *Applied Thermal Engineering* 287, 129495, doi:10.1016/j.applthermaleng.2025.129495 |
| Gyroid, diamond, primitive with water (CFD): heat transfer D > G > P, pressure drop D > G > P. | Zhang & Yang (2025), *Energies* 18(5), 1230, doi:10.3390/en18051230 |
| Meta-analysis of 57 TPMS studies: published Nu/f correlations scatter widely because of different hydraulic-diameter definitions, flow regimes, AM surface roughness and boundary conditions. | Al-Safadi, Ejaz, Shuja & Zubair (2026), *Results in Engineering* 29, 109402, doi:10.1016/j.rineng.2026.109402 |
| Polymer-printed gyroid HX (32 mm cube, 8 g): ~50 % more effective than a thermodynamically equivalent counter-flow HX at ~1/10 the size. | Kumar et al. (2022), *Applied Thermal Engineering*; Univ. Glasgow news release 4 Apr 2022 |
| LPBF 316L TPMS HX (**Primitive** lattice, planar two-fluid) for **water 60 °C / 25 °C** (same as our duty): 5 mm cells, minimum wall ≈ 0.5 mm, throats down to ≈ 0.5 mm; a **graded** lattice raised heat transfer 24.2 % (detailed simulation) and 23.3 % (experiment) over a uniform one at equal flow rates. Title: "Flow-priority optimization of additively manufactured variable-TPMS lattice heat exchanger based on macroscopic analysis". | Yanagihara, Iwasaki, Saso, Yamashita, Murakoshi & Takezawa, arXiv:2512.10207 |
| TPMS literature review: gyroid static mixers gave >60 % lower Δp and >240 % more heat transfer than circular tubes of the cell size; diamond and gyroid outperform PCHE channels but at higher dp/L. | Rao, Brechtl, Cramer & Nawaz (ORNL), engrxiv preprint 5827 |
| Laminar TPMS: Nu 3–5× a plain tube at Re ≈ 100 (Iyer et al. 2022); gyroid lowest Δp among sheet networks with diamond/gyroid highest Nu (Wang et al.); TPMS-sheet vs fins Nu up to +196 % (Tang et al.). | Summarised in R. Mazur, MSc thesis, Aalborg University (projekter.aau.dk, 2023) |

## 3. What this means for HX-v2

1. The double-pipe family (hairpin or coil) is limited by a single narrow annulus: to get h it must run fast, which costs pressure drop (D3: 75 kPa cold side). A coil adds curvature gain but also friction, and delays transition.
2. Plate and TPMS cores beat this by **many parallel short passages**: laminar h ∝ k/D_h at low velocity, with large area per volume. Kim et al. (2026) show a metal-printed gyroid matches/exceeds a commercial brazed PHE, with lower friction.
3. Published TPMS correlations disagree (Al-Safadi et al. 2026), so **HX-v2 uses its own validated OpenFOAM unit-cell CFD** for f(Re) and Nu(Re, Pr) at the porosities it needs, cross-checked against the literature trends above (D > G in Nu and Δp; Nu several × tube).
4. For the wastewater side we keep passages ≥ 2 mm and put an upstream strainer in the spec; the clean side may go to 1 mm (as D3). Grading the lattice (Yanagihara et al.) is listed as a further-work gain, not counted.

## Sources
- Kim et al. 2026 — https://pure.seoultech.ac.kr/en/publications/experimental-performance-comparison-between-a-gyroid-based-triply/
- Al-Safadi et al. 2026 — https://pure.kfupm.edu.sa/en/publications/quantitative-synthesis-and-correlations-of-heat-transfer-and-fric/
- Zhang & Yang 2025 — https://www.citedrive.com/en/discovery/numerical-simulation-of-convective-heat-transfer-in-gyroid-diamond-and-primitive-microstructures-using-water-as-the-working-fluid
- Yanagihara et al. — https://arxiv.org/pdf/2512.10207
- Kumar et al. 2022 (Glasgow) — https://www.gla.ac.uk/news/headline_845375_en.html
- Rao et al. (ORNL) — https://engrxiv.org/preprint/download/5827/version/7701/9727/8142
- Mazur MSc thesis — https://projekter.aau.dk/projekter/files/784197565/MasterThesis_Roman_Mazur_TEPE4_1002.pdf
- Saghir & Yahya 2024 (TPMS HX, COMSOL) — https://www.mdpi.com/1996-1073/17/17/4275
- Martin plate correlation (ht library source) — https://ht.readthedocs.io/en/latest/_modules/ht/conv_plate.html
- Rennie & Raghavan 2006 — https://iifiir.org/en/fridoc/numerical-studies-of-a-double-pipe-helical-heat-exchanger-126705
- Naess 2008 — https://repository.up.ac.za/handle/2263/42902
- Coil correlations (pychemqt docs) — https://pychemqt.readthedocs.io/en/latest/equipment.widget.helical.html
- Mirgolbabaei et al. 2025 (preprint) — https://www.preprints.org/manuscript/202511.0868/v1
- Not readable (rate-limited): Energies 18:4134 "Heat exchange and flow resistance in a heat exchanger based on a minimal surface of the gyroid type".
