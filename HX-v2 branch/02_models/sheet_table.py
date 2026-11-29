"""Precompute sheet geometry for TPMS sheets defined by two isovalues (A={F>cA}, B={F<cB}).
Table over labyrinth porosities phiA, phiB; wall thickness stats in units of a (cell size)."""
import json, numpy as np, tpms, sys
kind = sys.argv[1]
phis = [0.25, 0.30, 0.35, 0.40, 0.45]
rows = []
for pA in phis:
    for pB in phis:
        if pA + pB > 0.92:
            continue
        cA = tpms.c_for_porosity(kind, pA)
        cB = -tpms.c_for_porosity(kind, pB)
        g = tpms.sheet_geometry(kind, cA, cB, 1.0, n=128)
        cm = 0.5 * (cA + cB)
        Sv_mid = tpms.area_density(kind, cm, n=120)
        g.update(kind=kind, phiA_t=pA, phiB_t=pB, cA=cA, cB=cB, Sv_mid=Sv_mid)
        rows.append(g)
        print(kind, pA, pB, "phiW %.3f t_min/a %.4f t_mean/a %.4f t_max/a %.4f  phiW/Sv_mid %.4f" %
              (g["phiW"], g["t_min"], g["t_mean"], g["t_max"], g["phiW"] / Sv_mid), flush=True)
json.dump(rows, open(f"cfd/sheet_table_{kind}.json", "w"), indent=1)
