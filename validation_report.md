# hx_sim.py vs HX_Analytical_Model_v4.xlsx (cached values)

Script: validation script (not included in this repository)

## Part A: Rig_Model vs hx_sim.solve  (L_rig=0.57875 m from Inputs!C12, gap 4 mm, Ldev=L/2, HO_FACTOR=1)
Cells: Rig_Model row3 id, row5 arrangement, rows 8,9,10,11 (Vh,Vc,Th_in,Tc_in), rows 14,15,16 (Q,Th_out,Tc_out, pass 2), rows 118/106 (h_o,h_i pass 2).

| test | arr | Q wb [W] | Q py [W] | dQ % | dTh_out [K] | dTc_out [K] | h_o wb | h_o py | h_i wb | h_i py | Re_c wb |
|---|---|---|---|---|---|---|---|---|---|---|---|
| S1a-P1 | Par | 184.9 | 184.8 | -0.01 | -0.000 | -0.000 | 1167 | 1167 | 4381 | 4380 | 2019 |
| S1a-P2 | Par | 359.3 | 359.2 | -0.01 | -0.000 | -0.000 | 1152 | 1152 | 4924 | 4921 | 1964 |
| S1a-P3 | Par | 522.9 | 522.9 | -0.01 | -0.001 | -0.001 | 1149 | 1149 | 5305 | 5301 | 1981 |
| S1a-P4 | Par | 704.7 | 704.6 | -0.01 | -0.002 | -0.002 | 1178 | 1179 | 5672 | 5667 | 2165 |
| S1a-P5 | Par | 835.4 | 835.6 | +0.02 | -0.003 | -0.000 | 1432 | 1433 | 5660 | 5653 | 2653 |
| S1a-P6 | Par | 713.8 | 713.7 | -0.01 | -0.002 | -0.001 | 1148 | 1148 | 5713 | 5708 | 1966 |
| S1a-P7 | Par | 643.0 | 643.0 | +0.00 | -0.002 | -0.002 | 1016 | 1016 | 5679 | 5673 | 1400 |
| S1a-P8 | Par | 508.0 | 508.2 | +0.04 | -0.002 | -0.004 | 788 | 788 | 5757 | 5752 | 661 |
| S1a-C1 | Cou | 187.3 | 187.3 | -0.01 | +0.000 | -0.000 | 1166 | 1166 | 4439 | 4437 | 2013 |
| S1a-C2 | Cou | 360.6 | 360.5 | -0.01 | -0.000 | -0.000 | 1168 | 1168 | 4925 | 4923 | 2041 |
| S1a-C3 | Cou | 528.3 | 528.3 | -0.01 | -0.001 | -0.001 | 1162 | 1162 | 5355 | 5353 | 2022 |
| S1a-C4 | Cou | 703.8 | 703.7 | -0.01 | -0.002 | -0.002 | 1148 | 1148 | 5666 | 5663 | 1970 |
| S1a-C5 | Cou | 792.6 | 792.3 | -0.03 | -0.001 | -0.002 | 1335 | 1335 | 5754 | 5748 | 2494 |
| S1a-C6 | Cou | 711.8 | 711.8 | -0.01 | -0.002 | -0.002 | 1135 | 1135 | 5695 | 5691 | 1908 |
| S1a-C7 | Cou | 650.3 | 650.3 | -0.00 | -0.002 | -0.002 | 1031 | 1031 | 5710 | 5707 | 1458 |
| S1a-C8 | Cou | 506.5 | 506.6 | +0.03 | -0.002 | -0.004 | 793 | 793 | 5722 | 5720 | 674 |
| S1b-P1 | Par | 184.9 | 184.8 | -0.01 | -0.000 | -0.000 | 1167 | 1167 | 4381 | 4380 | 2019 |
| S1b-P2 | Par | 359.3 | 359.2 | -0.01 | -0.000 | -0.000 | 1152 | 1152 | 4924 | 4921 | 1964 |
| S1b-P3 | Par | 522.9 | 522.9 | -0.01 | -0.001 | -0.001 | 1149 | 1149 | 5305 | 5301 | 1981 |
| S1b-P4 | Par | 704.7 | 704.6 | -0.01 | -0.002 | -0.002 | 1178 | 1179 | 5672 | 5667 | 2165 |
| S1b-P5 | Par | 835.4 | 835.6 | +0.02 | -0.003 | -0.000 | 1432 | 1433 | 5660 | 5653 | 2653 |
| S1b-P6 | Par | 713.8 | 713.7 | -0.01 | -0.002 | -0.001 | 1148 | 1148 | 5713 | 5708 | 1966 |
| S1b-P7 | Par | 643.0 | 643.0 | +0.00 | -0.002 | -0.002 | 1016 | 1016 | 5679 | 5673 | 1400 |
| S1b-P8 | Par | 508.0 | 508.2 | +0.04 | -0.002 | -0.004 | 788 | 788 | 5757 | 5752 | 661 |
| S1b-C1 | Cou | 187.3 | 187.3 | -0.01 | +0.000 | -0.000 | 1166 | 1166 | 4439 | 4437 | 2013 |
| S1b-C2 | Cou | 360.6 | 360.5 | -0.01 | -0.000 | -0.000 | 1168 | 1168 | 4925 | 4923 | 2041 |
| S1b-C3 | Cou | 528.3 | 528.3 | -0.01 | -0.001 | -0.001 | 1162 | 1162 | 5355 | 5353 | 2022 |
| S1b-C4 | Cou | 703.8 | 703.7 | -0.01 | -0.002 | -0.002 | 1148 | 1148 | 5666 | 5663 | 1970 |
| S1b-C5 | Cou | 792.6 | 792.3 | -0.03 | -0.001 | -0.002 | 1335 | 1335 | 5754 | 5748 | 2494 |
| S1b-C6 | Cou | 711.8 | 711.8 | -0.01 | -0.002 | -0.002 | 1135 | 1135 | 5695 | 5691 | 1908 |
| S1b-C7 | Cou | 652.0 | 652.0 | -0.00 | -0.002 | -0.002 | 1031 | 1031 | 5791 | 5787 | 1458 |
| S1b-C8 | Cou | 506.5 | 506.6 | +0.03 | -0.002 | -0.004 | 793 | 793 | 5722 | 5720 | 674 |
| S2-P1 | Par | 180.7 | 180.7 | -0.01 | -0.000 | -0.000 | 1153 | 1153 | 4478 | 4476 | 1958 |
| S2-P2 | Par | 346.8 | 346.8 | -0.01 | -0.000 | -0.000 | 1179 | 1179 | 4827 | 4824 | 2113 |
| S2-P3 | Par | 512.4 | 512.4 | -0.01 | -0.001 | -0.001 | 1153 | 1154 | 5379 | 5375 | 2009 |
| S2-P4 | Par | 707.1 | 707.0 | -0.01 | -0.002 | -0.001 | 1183 | 1183 | 5813 | 5808 | 2177 |
| S2-P5 | Par | 810.0 | 810.3 | +0.04 | -0.004 | +0.000 | 1385 | 1386 | 5770 | 5764 | 2578 |
| S2-P6 | Par | 714.6 | 714.5 | -0.01 | -0.002 | -0.001 | 1167 | 1167 | 5701 | 5695 | 2066 |
| S2-P7 | Par | 643.9 | 644.0 | +0.00 | -0.002 | -0.002 | 1012 | 1012 | 5849 | 5844 | 1387 |
| S2-P8 | Par | 520.1 | 520.3 | +0.03 | -0.002 | -0.003 | 811 | 811 | 5819 | 5814 | 724 |
| S2-C1 | Cou | 189.9 | 189.9 | -0.01 | -0.000 | -0.000 | 1155 | 1155 | 4496 | 4495 | 1972 |
| S2-C2 | Cou | 353.5 | 353.5 | -0.01 | -0.000 | -0.000 | 1157 | 1157 | 4979 | 4977 | 1993 |
| S2-C3 | Cou | 523.9 | 523.8 | -0.01 | -0.001 | -0.001 | 1154 | 1154 | 5360 | 5358 | 1992 |
| S2-C4 | Cou | 718.6 | 718.5 | -0.01 | -0.002 | -0.002 | 1161 | 1161 | 5856 | 5853 | 2038 |
| S2-C5 | Cou | 832.2 | 832.1 | -0.02 | -0.002 | -0.001 | 1434 | 1434 | 5732 | 5726 | 2658 |
| S2-C6 | Cou | 716.0 | 715.9 | -0.01 | -0.002 | -0.001 | 1167 | 1167 | 5763 | 5760 | 2066 |
| S2-C7 | Cou | 624.3 | 624.3 | +0.00 | -0.002 | -0.002 | 991 | 991 | 5748 | 5745 | 1307 |
| S2-C8 | Cou | 528.8 | 529.0 | +0.03 | -0.002 | -0.004 | 811 | 811 | 5866 | 5864 | 725 |

Columns compared: 48; skipped (incomplete/other): 0
|dQ| %: max 0.04, median 0.01, mean 0.01; signed mean -0.00
max |dTh_out| 0.004 K, max |dTc_out| 0.004 K
Parallel: n=24 mean|dQ| 0.01%, max 0.04%
Counter: n=24 mean|dQ| 0.01%, max 0.03%
Worst 5 by |dQ|:
  S2-P5 Parallel dQ +0.04%  Q_wb 810.0 W  Re_c 2578  h_o wb/py 1385/1386  h_i wb/py 5770/5764
  S1a-P8 Parallel dQ +0.04%  Q_wb 508.0 W  Re_c 661  h_o wb/py 788/788  h_i wb/py 5757/5752
  S1b-P8 Parallel dQ +0.04%  Q_wb 508.0 W  Re_c 661  h_o wb/py 788/788  h_i wb/py 5757/5752
  S2-P8 Parallel dQ +0.03%  Q_wb 520.1 W  Re_c 724  h_o wb/py 811/811  h_i wb/py 5819/5814
  S1a-C8 Counter dQ +0.03%  Q_wb 506.5 W  Re_c 674  h_o wb/py 793/793  h_i wb/py 5722/5720
mean h_o py/wb = 1.0002; mean h_i py/wb = 0.9993

## Part B: Design_Sizing (cols E..I = D0..D4)
Cells: rows 5 desc, 6 arrangement, 7 Vh, 8 Th_in, 9 target Th_out, 10 Vc, 11 Tc_in, 13 D_to, 14 D_si (gap=(D_si-D_to)/2), 16/17 fouling tube/annulus [m2K/W], 20 L_pass, 21 F_ho, 94 Ldev (pass C), 31 Q, 41 Tc_out, 106 L, 112 U_o, 114 h_o, 109 passes, 122 dp_c, 120 dp_h, 107 convergence.
Fouling: hx_sim.UA monkeypatched in validate_wb.py adding R''_f,i/(pi Di) + R''_f,o/(pi Do) per metre in series (zero for D0-D3). HO_FACTOR = row 21 per case. hx_sim.py untouched.
Note: workbook props are evaluated at one mean temperature and a LMTD with Ldev fixed; Python marches with local props (so differences are expected to be small but non-zero).

| case | gap mm | Ldev | L wb [m] | Th_out py (target) | Tc_out py (wb) | Q py / wb [W] | h_o py / wb | U_o py / wb | dp_cold py / wb [Pa] | dp_hot py / wb | L at target (py bisect) | L py/wb |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 4.0 | 0.289 | 0.960 | 54.90 (54.9) | 24.33 (24.34) | 1112 / 1112 | 1151 / 1151 | 866 / 866 | 169 / 213 | 800 / 1252 | 0.959 | 0.999 |
| D1 | 4.0 | 1.000 | 4.008 | 49.63 (50) | 33.62 (33.19) | 2842 / 2749 | 826 / 778 | 672 / 641 | 772 / 817 | 3892 / 4438 | 3.827 | 0.955 |
| D2 | 4.0 | 1.000 | 11.647 | 39.82 (40) | 46.51 (46.50) | 5530 / 5508 | 983 / 965 | 765 / 759 | 2146 / 2175 | 11533 / 12148 | 11.426 | 0.981 |
| D3 | 1.0 | 1.000 | 4.459 | 40.06 (40) | 46.20 (46.50) | 5467 / 5508 | 4461 / 4498 | 1943 / 1982 | 74255 / 74760 | 4412 / 4980 | 4.487 | 1.006 |
| D4 | 4.0 | 1.000 | 16.771 | 39.85 (40) | 46.47 (46.50) | 5524 / 5508 | 992 / 965 | 530 / 527 | 3082 / 3111 | 16587 / 17258 | 16.485 | 0.983 |
(wb passes: [4, 5, 12, 5, 17], convergence B->C: [0, 0, 0, 0, 0]; wb dp_hot includes minor losses K=1.5, python dp excludes them)

## Conclusion

- Part A (rig, 48/48 tests, none skipped): Python reproduces the workbook to |dQ| max 0.04 %, median 0.01 %; outlet temperatures within 0.004 K. Parallel and counter are equally good. h_o and h_i agree to about 0.1 % (h_i is 0.05-0.1 % low in Python, from local vs mean-temperature properties). At NTU ~0.1-0.4 the two methods (cell-marching with local properties vs eps-NTU at mean-temperature properties) are practically identical; no outliers, including Re_c ~660 (P8/C8) and Re_c ~2650 (P5/C5).
- Part B (design, workbook L fed to Python): D0 matches exactly (Th_out 54.90 vs target 54.9; Q, h_o, U_o identical; L at target 0.959 vs 0.960 m). D2 and D4 agree within ~0.5 % in Q and ~2 % in L (python needs 1.9 % / 1.7 % less L; Th_out 39.8 vs 40). D3 (1 mm gap) python needs 0.6 % more L (4.487 vs 4.459 m; Th_out 40.06).
- Largest difference is D1: python Q 2842 vs 2749 W (+3.4 %), Th_out 49.63 vs 50, h_o 826 vs 778, and python needs 4.5 % less length (3.83 vs 4.01 m). D1's annulus Re is 2304, essentially on the 2300 transition boundary: workbook evaluates Re once at the mean cold temperature (blend factor ~0), whereas Python marches along the cold stream where viscosity falls and Re rises, so a good part of the length is in the blended regime with steeply rising Nu. D2/D3/D4 are in the transitional regime too but with less sensitivity.
- Other causes of small design differences: workbook uses one set of properties at the mean temperature plus LMTD; Python uses local properties, and enthalpy integration of piecewise cp.
- Pressure drops: python excludes the minor-loss sum (K = 1.5 each side) that the workbook includes; adding 1.5*rho*V^2/2 closes the gap (D0 dp_hot 800 + ~450 = 1250 vs 1252; D3 dp_cold 74255 + ~1100 = 75350 vs 74760, 0.8 % off) so the friction parts agree.
- D4 fouling was added in a local UA patch (R''/(pi D) per metre in series for both sides); with it python agrees with the workbook to 0.3 % in Q and 0.5 % in U_o.
- Caveat: the bisection on L uses the workbook's Ldev (row 94: 0.289 m for D0, 1 m otherwise) held fixed. hx_sim's own CASES has Ldev 0.829 for D3, which differs from the workbook's 1 m.
