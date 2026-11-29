"""Build HX_Analytical_Model_v5.xlsx from v4: adds the HX-v2 gyroid-lattice design (enhanced design) as live
formulas, next to the D3 hairpin benchmark. New sheets:
  Lattice_CFD  : unit-cell CFD data (f, Nu at Pr 3 and 7, gyroid phi 0.40), monotone (PCHIP) slopes in log-log,
                 porosity-correction fits, gyroid level-set geometry tables (c(phi), S(c), throat(phi), t_min grid)
  HXv2_Gyroid  : lattice geometry -> 3-pass effectiveness-NTU rating (clean and fouled) -> pressure drop ->
                 comparison with D3 (Design_Sizing) and with hx_sim.py -> core length needed for the D3 duty
Every existing sheet and formula of v4 is left untouched (README gets the new sheet descriptions).
usage: python3 build_hx_v5.py <v4.xlsx> <v5.xlsx>
"""
import sys, json
import numpy as np
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.workbook.defined_name import DefinedName
from openpyxl.comments import Comment
from pathlib import Path

ROOT = Path(__file__).parent
SRC, DST = sys.argv[1], sys.argv[2]
wb = openpyxl.load_workbook(SRC)

# ------------------------------------------------------------------ styles (copied from the v4 conventions)
F_TITLE = Font(name="Arial", size=14, bold=True, color="FFFFFFFF")
FILL_TITLE = PatternFill("solid", fgColor="FF1F3864")
F_SUB = Font(name="Arial", size=9, color="FF595959")
F_HDR = Font(name="Arial", size=9, bold=True, color="FFFFFFFF")
FILL_HDR = PatternFill("solid", fgColor="FF2F5597")
F_SEC = Font(name="Arial", size=10, bold=True, color="FF1F3864")
FILL_SEC = PatternFill("solid", fgColor="FFD9E1F2")
F_TXT = Font(name="Arial", size=10)
F_IN = Font(name="Arial", size=10, color="FF0000FF")
FILL_IN = PatternFill("solid", fgColor="FFFFF2CC")
F_LINK = Font(name="Arial", size=10, color="FF008000")
F_KEY = Font(name="Arial", size=10, bold=True)
FILL_KEY = PatternFill("solid", fgColor="FFE2EFDA")
F_NOTE = Font(name="Arial", size=8, color="FF7F7F7F")
F_REF = Font(name="Arial", size=10, color="FF7F7F7F")

def name(n, ref):
    wb.defined_names[n] = DefinedName(n, attr_text=ref)

# ------------------------------------------------------------------ data
corr = json.loads((ROOT / "cfd/tpms_corr_final.json").read_text())["gyroid"]
TF, TN3, TN7 = corr["table_f"], corr["table_Nu"]["3"], corr["table_Nu"]["7"]
FIT = corr["steady"]
geo = json.loads((ROOT / "cfd/geom_tables_gyroid.json").read_text())
thr = json.loads((ROOT / "cfd/throat_table.json").read_text())["gyroid"]
sheet_tab = json.loads((ROOT / "cfd/sheet_table_gyroid.json").read_text())
PA = sorted({r["phiA_t"] for r in sheet_tab}); PB = sorted({r["phiB_t"] for r in sheet_tab})
TMIN = {(r["phiA_t"], r["phiB_t"]): r["t_min"] for r in sheet_tab}

# ================================================================== sheet Lattice_CFD
ws = wb.create_sheet("Lattice_CFD", index=wb.sheetnames.index("Validation"))
ws["A1"] = "Lattice_CFD: gyroid unit-cell CFD data, interpolation slopes and level-set geometry (HX-v2)"
ws["A1"].font, ws["A1"].fill = F_TITLE, FILL_TITLE
for c in "BCDEFGHIJKLMNO":
    ws[f"{c}1"].fill = FILL_TITLE
ws.row_dimensions[1].height = 24
ws["A2"] = ("Periodic unit-cell CFD (OpenFOAM v1912, HX-v2 branch/03_cfd): laminar steady to Re 60, time-resolved "
            "Re 100-300; Nu above Re 60 on the time-mean flow (conservative design basis). Blue = CFD/geometry data. "
            "Black = formulas. Interpolation is monotone cubic (PCHIP) in log-log, as hx_sim.py.")
ws["A2"].font = F_SUB
hdr = ["Re", "ln Re", "h (interval)", "f (Darcy)", "ln f", "secant", "slope", "Nu Pr 3", "ln Nu3", "secant",
       "slope", "Nu Pr 7", "ln Nu7", "secant", "slope"]
r0 = 4
ws.cell(3, 1, "A. CFD table, gyroid labyrinth phi = 0.40 (Re and Nu on D_h, interstitial velocity)").font = F_SEC
for j, h in enumerate(hdr):
    c = ws.cell(r0, 1 + j, h); c.font, c.fill = F_HDR, FILL_HDR
    c.alignment = Alignment(horizontal="center", wrap_text=True)
n = len(TF["Re"]); R1, R2 = r0 + 1, r0 + n           # data rows 5..11
cols = {"Re": "A", "lnRe": "B", "h": "C", "f": "D", "lnf": "E", "sf": "F", "df": "G", "N3": "H", "lnN3": "I",
        "s3": "J", "d3": "K", "N7": "L", "lnN7": "M", "s7": "N", "d7": "O"}
for i in range(n):
    r = R1 + i
    for key, val in (("Re", TF["Re"][i]), ("f", TF["f"][i]), ("N3", TN3["Nu"][i]), ("N7", TN7["Nu"][i])):
        c = ws[f"{cols[key]}{r}"]; c.value = round(val, 6); c.font, c.fill = F_IN, FILL_IN
        c.number_format = "0.000"
    ws[f"B{r}"] = f"=LN(A{r})"
    for y, ly in (("f", "lnf"), ("N3", "lnN3"), ("N7", "lnN7")):
        ws[f"{cols[ly]}{r}"] = f"=LN({cols[y]}{r})"
    if i < n - 1:
        ws[f"C{r}"] = f"=B{r + 1}-B{r}"
        for ly, s in (("lnf", "sf"), ("lnN3", "s3"), ("lnN7", "s7")):
            ws[f"{cols[s]}{r}"] = f"=({cols[ly]}{r + 1}-{cols[ly]}{r})/C{r}"
    for s, d in (("sf", "df"), ("s3", "d3"), ("s7", "d7")):
        S = cols[s]
        if i == 0:     # one-sided three-point end slope with shape preservation (Fritsch-Carlson / scipy)
            e = f"((2*C{r}+C{r + 1})*{S}{r}-C{r}*{S}{r + 1})/(C{r}+C{r + 1})"
            ws[f"{cols[d]}{r}"] = (f"=IF(SIGN({e})<>SIGN({S}{r}),0,IF(AND(SIGN({S}{r})<>SIGN({S}{r + 1}),"
                                   f"ABS({e})>3*ABS({S}{r})),3*{S}{r},{e}))")
        elif i == n - 1:
            e = f"((2*C{r - 1}+C{r - 2})*{S}{r - 1}-C{r - 1}*{S}{r - 2})/(C{r - 1}+C{r - 2})"
            ws[f"{cols[d]}{r}"] = (f"=IF(SIGN({e})<>SIGN({S}{r - 1}),0,IF(AND(SIGN({S}{r - 1})<>SIGN({S}{r - 2}),"
                                   f"ABS({e})>3*ABS({S}{r - 1})),3*{S}{r - 1},{e}))")
        else:          # weighted harmonic mean of the neighbouring secants, 0 at an extremum
            w1, w2 = f"(2*C{r}+C{r - 1})", f"(C{r}+2*C{r - 1})"
            ws[f"{cols[d]}{r}"] = (f"=IF({S}{r - 1}*{S}{r}<=0,0,({w1}+{w2})/({w1}/{S}{r - 1}+{w2}/{S}{r}))")
    for k in ("lnRe", "h", "lnf", "sf", "df", "lnN3", "s3", "d3", "lnN7", "s7", "d7"):
        ws[f"{cols[k]}{r}"].number_format = "0.00000"
    for k in cols.values():
        cell = ws[f"{k}{r}"]
        if not (cell.font.color is not None and cell.font.color.rgb == "FF0000FF"):
            cell.font = F_TXT
ws[f"A{R2 + 1}"] = ("Source: HX-v2 branch, 03_cfd/data/tpms_corr_final.json (64³ steady, 48³/64³ transient). "
                    "Outside Re 10-300 the values are held at the end points (the design stays inside).")
ws[f"A{R2 + 1}"].font = F_NOTE
for key, col in (("CFD_Re", "A"), ("CFD_lnRe", "B"), ("CFD_lnF", "E"), ("CFD_dF", "G"), ("CFD_lnN3", "I"),
                 ("CFD_dN3", "K"), ("CFD_lnN7", "M"), ("CFD_dN7", "O")):
    name(key, f"Lattice_CFD!${col}${R1}:${col}${R2}")

# B. porosity correction fits
rb = R2 + 3
ws.cell(rb, 1, "B. Steady fits at three porosities (Re 10-60): f = C1/Re + C2·Re^m ; Nu = Nu0 + C·Re^m·Pr^n. "
               "Correction factor = fit(phi)/fit(0.40) at min(Re, 60), phi held within 0.30-0.50").font = F_SEC
fh = ["phi", "C1", "C2", "m (f)", "Nu0", "C", "m (Nu)", "n (Pr)"]
for j, h in enumerate(fh):
    c = ws.cell(rb + 1, 1 + j, h); c.font, c.fill = F_HDR, FILL_HDR; c.alignment = Alignment(horizontal="center")
for i, p in enumerate(("0.30", "0.40", "0.50")):
    r = rb + 2 + i
    vals = [float(p)] + list(FIT[p]["f"]) + list(FIT[p]["Nu"])
    for j, v in enumerate(vals):
        c = ws.cell(r, 1 + j, round(v, 8)); c.font, c.fill = F_IN, FILL_IN; c.number_format = "0.00000"
FR1, FR2 = rb + 2, rb + 4
for key, col in (("FIT_phi", "A"), ("FIT_C1", "B"), ("FIT_C2", "C"), ("FIT_mf", "D"), ("FIT_Nu0", "E"),
                 ("FIT_CN", "F"), ("FIT_mN", "G"), ("FIT_nN", "H")):
    name(key, f"Lattice_CFD!${col}${FR1}:${col}${FR2}")
ws.cell(FR2 + 1, 1, "Source: 03_cfd/data/tpms_corr_final.json ('steady'), fitted to the 64³ steady runs.").font = F_NOTE

# C. level-set geometry tables
rc = FR2 + 3
ws.cell(rc, 1, "C. Gyroid level-set geometry per unit cell size a: level c(phi) of a labyrinth with porosity phi; "
               "surface area per volume S(c)·a of the level surface; throat diameter / a; minimum wall / a").font = F_SEC
for j, h in enumerate(["phi", "level c", "", "level c", "S·a", "", "phi", "throat / a"]):
    if h:
        c = ws.cell(rc + 1, 1 + j, h); c.font, c.fill = F_HDR, FILL_HDR; c.alignment = Alignment(horizontal="center")
for i, (p, cc) in enumerate(zip(geo["phis"], geo["cs"])):
    for col, v in (("A", p), ("B", cc)):
        c = ws[f"{col}{rc + 2 + i}"]; c.value = round(v, 8); c.font, c.fill = F_IN, FILL_IN; c.number_format = "0.0000"
for i, (cg, S) in enumerate(zip(geo["cgrid"], geo["S"])):
    for col, v in (("D", cg), ("E", S)):
        c = ws[f"{col}{rc + 2 + i}"]; c.value = round(v, 8); c.font, c.fill = F_IN, FILL_IN; c.number_format = "0.0000"
tp = sorted(float(k) for k in thr)
for i, p in enumerate(tp):
    for col, v in (("G", p), ("H", thr[f"{p:.2f}"])):
        c = ws[f"{col}{rc + 2 + i}"]; c.value = round(v, 8); c.font, c.fill = F_IN, FILL_IN; c.number_format = "0.0000"
name("LS_phi", f"Lattice_CFD!$A${rc + 2}:$A${rc + 1 + len(geo['phis'])}")
name("LS_c", f"Lattice_CFD!$B${rc + 2}:$B${rc + 1 + len(geo['phis'])}")
name("LS_cg", f"Lattice_CFD!$D${rc + 2}:$D${rc + 1 + len(geo['cgrid'])}")
name("LS_S", f"Lattice_CFD!$E${rc + 2}:$E${rc + 1 + len(geo['cgrid'])}")
name("THR_phi", f"Lattice_CFD!$G${rc + 2}:$G${rc + 1 + len(tp)}")
name("THR_a", f"Lattice_CFD!$H${rc + 2}:$H${rc + 1 + len(tp)}")
# t_min grid (phiA down, phiB across)
rt = rc + 2 + len(tp) + 1
ws.cell(rt, 7, "t_min / a").font = F_HDR; ws.cell(rt, 7).fill = FILL_HDR
for j, pb in enumerate(PB):
    c = ws.cell(rt, 8 + j, pb); c.font, c.fill = F_HDR, FILL_HDR; c.number_format = "0.00"
for i, pa in enumerate(PA):
    c = ws.cell(rt + 1 + i, 7, pa); c.font, c.fill = F_HDR, FILL_HDR; c.number_format = "0.00"
    for j, pb in enumerate(PB):
        c = ws.cell(rt + 1 + i, 8 + j, round(TMIN[(pa, pb)], 8)); c.font, c.fill = F_IN, FILL_IN; c.number_format = "0.0000"
ws.cell(rt + 1 + len(PA), 7, "rows: phi_A (wastewater), columns: phi_B (clean)").font = F_NOTE
name("TM_pa", f"Lattice_CFD!$G${rt + 1}:$G${rt + len(PA)}")
name("TM_pb", f"Lattice_CFD!$H${rt}:${openpyxl.utils.get_column_letter(7 + len(PB))}${rt}")
name("TM_grid", f"Lattice_CFD!$H${rt + 1}:${openpyxl.utils.get_column_letter(7 + len(PB))}${rt + len(PA)}")
ws.cell(rc + 2 + len(geo["phis"]), 1, "Source: 03_cfd/data/geom_tables_gyroid.json, throat_table.json, "
        "sheet_table_gyroid.json (marching-cubes surface areas and distance-field wall thickness on the exact level set).").font = F_NOTE
for col, w in zip("ABCDEFGHIJKLMNO", (11, 9, 9, 10, 9, 9, 9, 10, 9, 9, 9, 10, 9, 9, 9)):
    ws.column_dimensions[col].width = w
ws.freeze_panes = "A4"

# ================================================================== sheet HXv2_Gyroid
g = wb.create_sheet("HXv2_Gyroid", index=wb.sheetnames.index("Design_Sizing") + 1)
g["A1"] = "HX-v2 gyroid-lattice cartridge (enhanced design): rating, pressure drop and comparison with D3"
for c in "ABCDEF":
    g[f"{c}1"].fill = FILL_TITLE
g["A1"].font = F_TITLE
g.row_dimensions[1].height = 24
g["A2"] = ("3D-printed 316L cartridge: wastewater in labyrinth A, clean water in labyrinth B, counter flow. "
           "Rating = effectiveness-NTU with properties at the stream mean temperatures (3 passes). "
           "Lattice f and Nu from Lattice_CFD. Blue = edit, green = link, light green = key result.")
g["A2"].font = F_SUB
for j, h in enumerate(["Quantity", "Symbol", "Unit", "Equation / note", "HX-v2 clean", "HX-v2 fouled"]):
    c = g.cell(3, 1 + j, h); c.font, c.fill = F_HDR, FILL_HDR
    if j >= 4:
        c.alignment = Alignment(horizontal="center", wrap_text=True)
for col, w in zip("ABCDEF", (46, 10, 9, 52, 17, 17)):
    g.column_dimensions[col].width = w
g.freeze_panes = "E4"

ROW = {}
cur = [4]
def sec(title):
    r = cur[0]
    g.cell(r, 1, title).font = F_SEC
    for c in range(1, 7):
        g.cell(r, c).fill = FILL_SEC
    cur[0] += 1
    return r

def line(key, label, sym, unit, note, E, F="__same__", fmt="0.000", kind="calc", outline=0):
    """E/F: python value (input) or formula string with {E}/{F}-style placeholders resolved per column."""
    r = cur[0]
    ROW[key] = r
    g.cell(r, 1, label).font = F_TXT
    g.cell(r, 2, sym).font = F_TXT
    g.cell(r, 3, unit).font = F_TXT
    g.cell(r, 4, note).font = F_NOTE
    for col, v in (("E", E), ("F", E if F == "__same__" else F)):
        if v is None or v is False:
            continue
        if isinstance(v, str) and v.startswith("="):
            val = v.replace("{c}", col)
            val = _sub(val, col)
        else:
            val = v
        cell = g[f"{col}{r}"]
        cell.value = val
        cell.number_format = fmt
        cell.font = {"in": F_IN, "link": F_LINK, "key": F_KEY, "ref": F_REF}.get(kind, F_TXT)
        if kind == "in":
            cell.fill = FILL_IN
        if kind == "key":
            cell.fill = FILL_KEY
    if outline:
        g.row_dimensions[r].outlineLevel = outline
        g.row_dimensions[r].hidden = True
    cur[0] += 1
    return r

import re
def _sub(f, col):
    """replace [key] by the cell of that key in column col"""
    return re.sub(r"\[(\w+)\]", lambda m: f"{col}{ROW[m.group(1)]}", f)

def prop(p, T):     # property at temperature cell expression T (same FORECAST/OFFSET pattern as Design_Sizing)
    return f"=FORECAST({T},OFFSET(W_{p},MATCH({T},W_T,1)-1,0,2,1),OFFSET(W_T,MATCH({T},W_T,1)-1,0,2,1))"

def lin(T, xr, yr):  # linear table interpolation
    return f"FORECAST({T},OFFSET({yr},MATCH({T},{xr},1)-1,0,2,1),OFFSET({xr},MATCH({T},{xr},1)-1,0,2,1))"

# ---------------------------------------------------------------- inputs
sec("Design inputs (blue = edit)")
line("desc", "Case description", "", "", "", "HX-v2 as designed (clean)", "HX-v2 fouled (as Design_Sizing D4)", fmt="General", kind="in")
line("Vh", "Hot (wastewater) flow rate", "V̇_h", "L/min", "Same duty as D3", 4, fmt="0.00", kind="in")
line("Thi", "Hot inlet temperature", "T_h,in", "°C", "", 60, fmt="0.0", kind="in")
line("Vc", "Cold water flow rate", "V̇_c", "L/min", "", 3, fmt="0.00", kind="in")
line("Tci", "Cold inlet temperature", "T_c,in", "°C", "", 20, fmt="0.0", kind="in")
line("D", "Lattice core diameter", "D", "m", "Selected by the HX-v2 optimisation (2.52 L envelope, 40% of the hairpin's)", 0.075, fmt="0.0000", kind="in")
line("L", "Lattice core length (heat-transfer length)", "L", "m", "Header zones at both ends are extra and not credited", 0.28, fmt="0.000", kind="in")
line("a", "Gyroid cell size", "a", "m", "Smallest cell that keeps the 2.0 mm wastewater throat and 0.5 mm wall", 0.0055, fmt="0.0000", kind="in")
line("phiA", "Porosity of labyrinth A (wastewater)", "φ_A", "–", "Table range 0.20-0.55; CFD correction range 0.30-0.50", 0.40, fmt="0.00", kind="in")
line("phiB", "Porosity of labyrinth B (clean water)", "φ_B", "–", "0.25 is held at the 0.30 correction (≈5% high on cold Nu)", 0.25, fmt="0.00", kind="in")
line("kw", "Wall conductivity (316L)", "k_w", "W/m·K", "As Design_Sizing", 15, fmt="0.0", kind="in")
line("Rfh", "Fouling, wastewater side", "R″_f,h", "m²K/W", "Fouled column uses the D4 values", 0, 0.0004, fmt="0.0000", kind="in")
line("Rfc", "Fouling, clean side", "R″_f,c", "m²K/W", "", 0, 0.0001, fmt="0.0000", kind="in")
line("dport", "Port bore", "d_port", "m", "Both streams", 0.015, fmt="0.000", kind="in")
line("Kh", "Minor-loss sum, hot ports and cone plenums", "ΣK_h", "–", "Assumed", 1.5, fmt="0.0", kind="in")
line("Kc", "Minor-loss sum, cold ports and ring manifolds", "ΣK_c", "–", "Assumed", 2.0, fmt="0.0", kind="in")
line("hf", "Cold header loss factor", "–", "–", "Header Δp ≈ factor·(core dp/dx)·R per header; 2-D header model gave 29 Pa vs 42 Pa allowed", 0.5, fmt="0.00", kind="in")

# ---------------------------------------------------------------- geometry
sec("Lattice geometry (gyroid level set, tables on Lattice_CFD)")
line("Lhdr", "Header-zone length (each end)", "L_hdr", "m", "D/4 (cold-water ring-manifold windows)", "=[D]/4", fmt="0.0000")
line("phiW", "Wall volume fraction", "φ_W", "–", "1 − φ_A − φ_B", "=1-[phiA]-[phiB]", fmt="0.000")
line("cA", "Level of labyrinth A", "c_A", "–", "c(φ_A), table C", "=" + lin("[phiA]", "LS_phi", "LS_c"), fmt="0.0000")
line("cB", "Level of labyrinth B (inverted)", "c_B*", "–", "c(φ_B); B = {F < −c_B*}", "=" + lin("[phiB]", "LS_phi", "LS_c"), fmt="0.0000")
line("SA", "Surface density of A per cell", "S_A·a", "–", "S(c_A)", "=" + lin("[cA]", "LS_cg", "LS_S"), fmt="0.0000")
line("SB", "Surface density of B per cell", "S_B·a", "–", "S(c_B*)", "=" + lin("[cB]", "LS_cg", "LS_S"), fmt="0.0000")
line("Sm", "Surface density of the wall mid-surface", "S_m·a", "–", "S((c_A − c_B*)/2)", "=" + lin("([cA]-[cB])/2", "LS_cg", "LS_S"), fmt="0.0000")
line("Afr", "Frontal area of the core", "A_fr", "m²", "πD²/4", "=PI()*[D]^2/4", fmt="0.000000")
line("SvA", "Wetted area per core volume, A", "S_v,A", "m²/m³", "S_A·a / a", "=[SA]/[a]", fmt="0.0")
line("SvB", "Wetted area per core volume, B", "S_v,B", "m²/m³", "", "=[SB]/[a]", fmt="0.0")
line("Svm", "Wall mid-surface area per core volume", "S_v,m", "m²/m³", "Heat-transfer area basis", "=[Sm]/[a]", fmt="0.0")
line("DhA", "Hydraulic diameter, A", "D_h,A", "m", "4φ_A / S_v,A", "=4*[phiA]/[SvA]", fmt="0.00000")
line("DhB", "Hydraulic diameter, B", "D_h,B", "m", "4φ_B / S_v,B", "=4*[phiB]/[SvB]", fmt="0.00000")
line("teff", "Mean wall thickness", "t_eff", "m", "φ_W / S_v,m", "=[phiW]/[Svm]", fmt="0.00000")
line("tmin", "Minimum wall thickness", "t_min", "m", "Bilinear on the t_min grid × a (LPBF rule ≥ 0.5 mm)",
     "=[a]*((1-([phiA]-INDEX(TM_pa,MIN(MATCH([phiA],TM_pa,1),4)))/(INDEX(TM_pa,MIN(MATCH([phiA],TM_pa,1),4)+1)-INDEX(TM_pa,MIN(MATCH([phiA],TM_pa,1),4))))"
     "*((1-([phiB]-INDEX(TM_pb,1,MIN(MATCH([phiB],TM_pb,1),4)))/(INDEX(TM_pb,1,MIN(MATCH([phiB],TM_pb,1),4)+1)-INDEX(TM_pb,1,MIN(MATCH([phiB],TM_pb,1),4))))"
     "*INDEX(TM_grid,MIN(MATCH([phiA],TM_pa,1),4),MIN(MATCH([phiB],TM_pb,1),4))"
     "+(([phiB]-INDEX(TM_pb,1,MIN(MATCH([phiB],TM_pb,1),4)))/(INDEX(TM_pb,1,MIN(MATCH([phiB],TM_pb,1),4)+1)-INDEX(TM_pb,1,MIN(MATCH([phiB],TM_pb,1),4))))"
     "*INDEX(TM_grid,MIN(MATCH([phiA],TM_pa,1),4),MIN(MATCH([phiB],TM_pb,1),4)+1))"
     "+(([phiA]-INDEX(TM_pa,MIN(MATCH([phiA],TM_pa,1),4)))/(INDEX(TM_pa,MIN(MATCH([phiA],TM_pa,1),4)+1)-INDEX(TM_pa,MIN(MATCH([phiA],TM_pa,1),4))))"
     "*((1-([phiB]-INDEX(TM_pb,1,MIN(MATCH([phiB],TM_pb,1),4)))/(INDEX(TM_pb,1,MIN(MATCH([phiB],TM_pb,1),4)+1)-INDEX(TM_pb,1,MIN(MATCH([phiB],TM_pb,1),4))))"
     "*INDEX(TM_grid,MIN(MATCH([phiA],TM_pa,1),4)+1,MIN(MATCH([phiB],TM_pb,1),4))"
     "+(([phiB]-INDEX(TM_pb,1,MIN(MATCH([phiB],TM_pb,1),4)))/(INDEX(TM_pb,1,MIN(MATCH([phiB],TM_pb,1),4)+1)-INDEX(TM_pb,1,MIN(MATCH([phiB],TM_pb,1),4))))"
     "*INDEX(TM_grid,MIN(MATCH([phiA],TM_pa,1),4)+1,MIN(MATCH([phiB],TM_pb,1),4)+1)))", fmt="0.00000")
line("thA", "Smallest passage (throat), wastewater side", "d_t,A", "m", "Rule ≥ 2.0 mm (fibres, solids)", "=[a]*" + lin("[phiA]", "THR_phi", "THR_a"), fmt="0.00000")
line("thB", "Smallest passage (throat), clean side", "d_t,B", "m", "Rule ≥ 1.0 mm", "=[a]*" + lin("[phiB]", "THR_phi", "THR_a"), fmt="0.00000")
line("rules", "Manufacturing / fouling rules", "", "", "Throats 2.0 / 1.0 mm, wall 0.5 mm",
     '=IF(AND([thA]>=0.002,[thB]>=0.001,[tmin]>=0.0005),"OK","BREAKS A RULE")', fmt="General")
line("Aw", "Heat-transfer area (wall mid-surface)", "A", "m²", "S_v,m·A_fr·L", "=[Svm]*[Afr]*[L]", fmt="0.000", kind="key")
line("Rw", "Wall resistance per metre of core", "R′_w", "m·K/W", "t_eff/(k_w·S_v,m·A_fr)", "=[teff]/([kw]*[Svm]*[Afr])", fmt="0.000E+00")
line("mh", "Hot mass flow", "ṁ_h", "kg/s", "ρ at the inlet temperature (as hx_sim.py)", "=" + prop("rho", "[Thi]")[1:] + "*[Vh]/60000", fmt="0.00000")
line("mc", "Cold mass flow", "ṁ_c", "kg/s", "", "=" + prop("rho", "[Tci]")[1:] + "*[Vc]/60000", fmt="0.00000")

# ---------------------------------------------------------------- rating passes
def pchip(key, x, k, t):     # value at x=ln(Re) of table key (F, N3, N7) given interval k and position t
    y, d = {"F": ("CFD_lnF", "CFD_dF"), "N3": ("CFD_lnN3", "CFD_dN3"), "N7": ("CFD_lnN7", "CFD_dN7")}[key]
    hh = f"(INDEX(CFD_lnRe,{k}+1)-INDEX(CFD_lnRe,{k}))"
    return (f"=EXP((2*{t}^3-3*{t}^2+1)*INDEX({y},{k})+({t}^3-2*{t}^2+{t})*{hh}*INDEX({d},{k})"
            f"+(-2*{t}^3+3*{t}^2)*INDEX({y},{k}+1)+({t}^3-{t}^2)*{hh}*INDEX({d},{k}+1))")

def ratio(kind, phi, Re, Pr="5"):   # porosity correction fit(phi)/fit(0.40) at min(Re, 60)
    R = f"MIN({Re},60)"
    pc = f"MIN(MAX({phi},0.3),0.5)"
    def val(i):
        if kind == "f":
            return f"(INDEX(FIT_C1,{i})/{R}+INDEX(FIT_C2,{i})*{R}^INDEX(FIT_mf,{i}))"
        return f"(INDEX(FIT_Nu0,{i})+INDEX(FIT_CN,{i})*{R}^INDEX(FIT_mN,{i})*{Pr}^INDEX(FIT_nN,{i}))"
    w1, w2 = f"(({pc}-0.3)/0.1)", f"(({pc}-0.4)/0.1)"
    return (f"=IF({pc}<=0.4,((1-{w1})*{val(1)}+{w1}*{val(2)})/{val(2)},((1-{w2})*{val(2)}+{w2}*{val(3)})/{val(2)})")

def side(p, s, label, phi, Dh, Sv, m, mu, Pr, k):
    """Re -> f, Nu -> h for one labyrinth in pass p; s = 'h' or 'c'"""
    o = 1 if p < 3 else 0
    K = lambda n: f"{n}{s}{p}"
    line(K("Re"), f"{label} Reynolds number (D_h, interstitial)", f"Re_{s}", "–", "ṁ·D_h/(φ·A_fr·μ)",
         f"=[m{s}]*[{Dh}]/([{phi}]*[Afr]*[{mu}])", fmt="0.0", outline=o)
    line(K("x"), f"{label} ln Re for the table (held at Re 10-300)", "", "–", "",
         f"=LN(MIN(MAX([{K('Re')}],INDEX(CFD_Re,1)),INDEX(CFD_Re,ROWS(CFD_Re))))", fmt="0.0000", outline=o)
    line(K("ki"), f"{label} table interval", "", "–", "", f"=MIN(MATCH([{K('x')}],CFD_lnRe,1),ROWS(CFD_Re)-1)", fmt="0", outline=o)
    line(K("t"), f"{label} position in interval", "", "–", "",
         f"=([{K('x')}]-INDEX(CFD_lnRe,[{K('ki')}]))/(INDEX(CFD_lnRe,[{K('ki')}]+1)-INDEX(CFD_lnRe,[{K('ki')}]))", fmt="0.0000", outline=o)
    line(K("f0"), f"{label} f at φ = 0.40 (CFD)", "", "–", "PCHIP in log-log", pchip("F", "", f"[{K('ki')}]", f"[{K('t')}]"), fmt="0.000", outline=o)
    line(K("n3"), f"{label} Nu at Pr 3 (CFD)", "", "–", "", pchip("N3", "", f"[{K('ki')}]", f"[{K('t')}]"), fmt="0.000", outline=o)
    line(K("n7"), f"{label} Nu at Pr 7 (CFD)", "", "–", "", pchip("N7", "", f"[{K('ki')}]", f"[{K('t')}]"), fmt="0.000", outline=o)
    line(K("rf"), f"{label} porosity correction, f", "", "–", "Table B", ratio("f", f"[{phi}]", f"[{K('Re')}]"), fmt="0.0000", outline=o)
    line(K("rn"), f"{label} porosity correction, Nu", "", "–", "Table B", ratio("Nu", f"[{phi}]", f"[{K('Re')}]", f"[{Pr}]"), fmt="0.0000", outline=o)
    line(K("f"), f"{label} Darcy friction factor", f"f_{s}", "–", "", f"=[{K('f0')}]*[{K('rf')}]", fmt="0.000", outline=o)
    line(K("Nu"), f"{label} Nusselt number", f"Nu_{s}", "–", "Power law in Pr between Pr 3 and 7",
         f"=[{K('n3')}]*([{Pr}]/3)^(LN([{K('n7')}]/[{K('n3')}])/LN(7/3))*[{K('rn')}]", fmt="0.000", outline=o)
    line(K("hh"), f"{label} heat transfer coefficient", f"h_{s}", "W/m²K", "Nu·k/D_h", f"=[{K('Nu')}]*[{k}]/[{Dh}]", fmt="#,##0", outline=o)

def rating_pass(p):
    o = 1 if p < 3 else 0
    sec(f"Rating, pass {p}" + (" (final)" if p == 3 else " (collapsed: click + on the left)"))
    if p == 1:
        line("Thm1", "Hot bulk mean temperature (start guess)", "T_h,m", "°C", "T_h,in − 10 K", "=[Thi]-10", fmt="0.00", outline=o)
        line("Tcm1", "Cold bulk mean temperature (start guess)", "T_c,m", "°C", "T_c,in + 10 K", "=[Tci]+10", fmt="0.00", outline=o)
    else:
        line(f"Thm{p}", "Hot bulk mean temperature", "T_h,m", "°C", "From the previous pass", f"=([Thi]+[Tho{p - 1}])/2", fmt="0.00", outline=o)
        line(f"Tcm{p}", "Cold bulk mean temperature", "T_c,m", "°C", "", f"=([Tci]+[Tco{p - 1}])/2", fmt="0.00", outline=o)
    for s, T in (("h", f"Thm{p}"), ("c", f"Tcm{p}")):
        for q, sym in (("rho", "ρ"), ("cp", "c_p"), ("k", "k"), ("mu", "μ"), ("Pr", "Pr")):
            line(f"{q}{s}{p}", f"{'Hot' if s == 'h' else 'Cold'} {sym} at mean T", f"{sym}_{s}", "", "Props sheet",
                 prop(q, f"[{T}]"), fmt="0.0000E+00" if q == "mu" else "0.0000", outline=o)
    side(p, "h", "Hot:", "phiA", "DhA", "SvA", "mh", f"muh{p}", f"Prh{p}", f"kh{p}")
    side(p, "c", "Cold:", "phiB", "DhB", "SvB", "mc", f"muc{p}", f"Prc{p}", f"kc{p}")
    line(f"UAp{p}", "Overall conductance per metre of core", "UA′", "W/m·K",
         "1/[1/(h_h S_v,A A_fr) + R″_f,h/(S_v,A A_fr) + R′_w + R″_f,c/(S_v,B A_fr) + 1/(h_c S_v,B A_fr)]",
         f"=1/(1/([hhh{p}]*[SvA]*[Afr])+[Rfh]/([SvA]*[Afr])+[Rw]+[Rfc]/([SvB]*[Afr])+1/([hhc{p}]*[SvB]*[Afr]))",
         fmt="#,##0", outline=o)
    line(f"UA{p}", "Overall conductance", "UA", "W/K", "UA′·L", f"=[UAp{p}]*[L]", fmt="#,##0.0", outline=o)
    line(f"Ch{p}", "Hot capacity rate", "C_h", "W/K", "", f"=[mh]*[cph{p}]", fmt="0.00", outline=o)
    line(f"Cc{p}", "Cold capacity rate", "C_c", "W/K", "", f"=[mc]*[cpc{p}]", fmt="0.00", outline=o)
    line(f"Cmin{p}", "C_min", "C_min", "W/K", "", f"=MIN([Ch{p}],[Cc{p}])", fmt="0.00", outline=o)
    line(f"cr{p}", "Capacity ratio", "c", "–", "", f"=[Cmin{p}]/MAX([Ch{p}],[Cc{p}])", fmt="0.0000", outline=o)
    line(f"NTU{p}", "Number of transfer units", "NTU", "–", "UA/C_min", f"=[UA{p}]/[Cmin{p}]", fmt="0.000", outline=o)
    line(f"eps{p}", "Effectiveness (counter flow)", "ε", "–", "Eq. for double pipe, counter flow",
         f"=IF(ABS(1-[cr{p}])<0.000001,[NTU{p}]/(1+[NTU{p}]),(1-EXP(-[NTU{p}]*(1-[cr{p}])))/(1-[cr{p}]*EXP(-[NTU{p}]*(1-[cr{p}]))))",
         fmt="0.0000", outline=o)
    line(f"Q{p}", "Heat recovered", "Q", "W", "ε·C_min·(T_h,in − T_c,in)", f"=[eps{p}]*[Cmin{p}]*([Thi]-[Tci])", fmt="#,##0.0", outline=o)
    line(f"Tho{p}", "Hot outlet temperature", "T_h,out", "°C", "", f"=[Thi]-[Q{p}]/[Ch{p}]", fmt="0.00", outline=o)
    line(f"Tco{p}", "Cold outlet temperature", "T_c,out", "°C", "", f"=[Tci]+[Q{p}]/[Cc{p}]", fmt="0.00", outline=o)

for p in (1, 2, 3):
    rating_pass(p)

# ---------------------------------------------------------------- results
sec("HX-v2 RESULTS")
line("Q", "Heat recovered", "Q", "W", "", "=[Q3]", fmt="#,##0", kind="key")
line("eps", "Effectiveness", "ε", "–", "", "=[eps3]", fmt="0.000", kind="key")
line("Tho", "Wastewater outlet temperature", "T_h,out", "°C", "", "=[Tho3]", fmt="0.00", kind="key")
line("Tco", "Clean-water outlet temperature", "T_c,out", "°C", "", "=[Tco3]", fmt="0.00", kind="key")
line("UA", "Overall conductance", "UA", "W/K", "", "=[UA3]", fmt="#,##0")
line("NTU", "NTU", "NTU", "–", "", "=[NTU3]", fmt="0.00")
line("Uw", "U on the wall mid-surface area", "U", "W/m²K", "UA/A", "=[UA3]/[Aw]", fmt="#,##0")
line("chg", "Change in Q, pass 2 → 3", "", "–", "Converged when ≈ 0", "=ABS([Q3]-[Q2])/[Q3]", fmt="0.0E+00")
line("uh", "Hot interstitial velocity", "u_h", "m/s", "ṁ/(ρ φ A_fr)", "=[mh]/([rhoh3]*[phiA]*[Afr])", fmt="0.0000")
line("uc", "Cold interstitial velocity", "u_c", "m/s", "", "=[mc]/([rhoc3]*[phiB]*[Afr])", fmt="0.0000")
line("gh", "Hot core pressure gradient", "dp/dx", "Pa/m", "f/D_h·ρu²/2", "=[fh3]/[DhA]*[rhoh3]*[uh]^2/2", fmt="#,##0")
line("gc", "Cold core pressure gradient", "dp/dx", "Pa/m", "", "=[fc3]/[DhB]*[rhoc3]*[uc]^2/2", fmt="#,##0")
line("dph", "Wastewater pressure drop (core + header zones + ports)", "Δp_h", "Pa",
     "dp/dx·(L + 2 L_hdr) + ΣK_h·ρ(T_h,in)·u_port²/2",
     "=[gh]*([L]+2*[Lhdr])+[Kh]*" + prop("rho", "[Thi]")[1:] + "*([Vh]/60000/(PI()*[dport]^2/4))^2/2", fmt="#,##0", kind="key")
line("dpc", "Clean-water pressure drop (core + headers + ports)", "Δp_c", "Pa",
     "dp/dx·L + 2·factor·dp/dx·R·max(1, D/4L_hdr) + ΣK_c·ρ u_port²/2",
     "=[gc]*[L]+2*[hf]*[gc]*[D]/2*MAX(1,[D]/(4*[Lhdr]))+[Kc]*" + prop("rho", "[Tci]")[1:] + "*([Vc]/60000/(PI()*[dport]^2/4))^2/2",
     fmt="#,##0", kind="key")
line("W", "Total pumping power", "Ẇ", "W", "V̇_h Δp_h + V̇_c Δp_c", "=[Vh]/60000*[dph]+[Vc]/60000*[dpc]", fmt="0.000", kind="key")
line("QW", "Heat recovered per pumping watt", "Q/Ẇ", "W/W", "", "=[Q]/[W]", fmt="#,##0")

# ---------------------------------------------------------------- check against hx_sim.py
sec("Check against the 1-D numerical model (hx_sim.py, local properties, 200 cells)")
line("simQ", "hx_sim.py heat recovered", "Q", "W", "hx_sim.py run 17 Oct 2026 (constant)", 7716.9, 6810.8, fmt="#,##0", kind="ref")
line("simTho", "hx_sim.py wastewater outlet", "T_h,out", "°C", "", 31.84, False, fmt="0.00", kind="ref")
line("simTco", "hx_sim.py clean-water outlet", "T_c,out", "°C", "", 56.98, False, fmt="0.00", kind="ref")
line("dQsim", "Analytical vs numerical heat rate", "", "–", "(Q_workbook − Q_sim)/Q_sim", "=([Q]-[simQ])/[simQ]", fmt="0.00%")

# ---------------------------------------------------------------- comparison with D3
sec("Comparison with the D3 hairpin benchmark (Design_Sizing, case D3)")
line("d3Q", "D3 heat duty", "Q", "W", "Design_Sizing H31", "=Design_Sizing!$H$31", False, fmt="#,##0", kind="link")
line("d3eps", "D3 effectiveness", "ε", "–", "Design_Sizing H44", "=Design_Sizing!$H$44", False, fmt="0.000", kind="link")
line("d3L", "D3 tube length", "L", "m", "Design_Sizing H106", "=Design_Sizing!$H$106", False, fmt="0.00", kind="link")
line("d3dpc", "D3 cold-side pressure drop", "Δp_c", "Pa", "Design_Sizing H122", "=Design_Sizing!$H$122", False, fmt="#,##0", kind="link")
line("d3W", "D3 pumping power", "Ẇ", "W", "Design_Sizing H123", "=Design_Sizing!$H$123", False, fmt="0.00", kind="link")
line("rQ", "HX-v2 heat recovered relative to D3", "", "–", "", "=[Q]/[d3Q]", False, fmt="0.00\"×\"", kind="key")
line("rW", "D3 pumping power relative to HX-v2", "", "–", "", "=[d3W]/[W]", False, fmt="0\"×\"", kind="key")

# ---------------------------------------------------------------- sizing for the D3 duty
sec("Sizing: core length that just meets the D3 duty (T_h,out = 40 °C), same lattice and diameter")
line("sTho", "Target hot outlet temperature", "T_h,out", "°C", "D3 design target", 40, False, fmt="0.0", kind="in")
line("sThm", "Hot bulk mean temperature", "T_h,m", "°C", "", "=([Thi]+[sTho])/2", False, fmt="0.00")
line("scph", "Hot cp", "c_p,h", "J/kg·K", "", prop("cp", "[sThm]"), False, fmt="0.0")
line("sQ", "Required duty", "Q", "W", "ṁ_h c_p,h (T_h,in − T_h,out)", "=[mh]*[scph]*([Thi]-[sTho])", False, fmt="#,##0")
line("sTco", "Cold outlet (energy balance, cp from pass 3)", "T_c,out", "°C", "", "=[Tci]+[sQ]/([mc]*[cpc3])", False, fmt="0.00")
line("sTcm", "Cold bulk mean temperature", "T_c,m", "°C", "", "=([Tci]+[sTco])/2", False, fmt="0.00")
for q in ("rho", "cp", "k", "mu", "Pr"):
    for s, T in (("h", "sThm"), ("c", "sTcm")):
        if q == "cp" and s == "h":
            continue
        line(f"s{q}{s}", f"{'Hot' if s == 'h' else 'Cold'} {q} at mean T", "", "", "Props sheet", prop(q, f"[{T}]"), False,
             fmt="0.0000E+00" if q == "mu" else "0.0000", outline=1)
ROW["scph_"] = ROW["scph"]
# lattice sides at the sizing temperatures (reuse the side() block with pass label 9)
for key in ("mh", "mc"):
    pass
ROW["kh9"], ROW["kc9"] = ROW["skh"], ROW["skc"]
ROW["muh9"], ROW["muc9"] = ROW["smuh"], ROW["smuc"]
ROW["Prh9"], ROW["Prc9"] = ROW["sPrh"], ROW["sPrc"]
side(9, "h", "Hot (sizing):", "phiA", "DhA", "SvA", "mh", "muh9", "Prh9", "kh9")
side(9, "c", "Cold (sizing):", "phiB", "DhB", "SvB", "mc", "muc9", "Prc9", "kc9")
for r in range(ROW["Reh9"], cur[0]):
    g.row_dimensions[r].outlineLevel = 1; g.row_dimensions[r].hidden = True
    g[f"F{r}"] = None
line("sUAp", "Conductance per metre at these temperatures", "UA′", "W/m·K", "",
     "=1/(1/([hhh9]*[SvA]*[Afr])+[Rfh]/([SvA]*[Afr])+[Rw]+[Rfc]/([SvB]*[Afr])+1/([hhc9]*[SvB]*[Afr]))", False, fmt="#,##0")
line("sCh", "C_h", "", "W/K", "", "=[mh]*[scph]", False, fmt="0.00")
line("sCc", "C_c", "", "W/K", "", "=[mc]*[scpc]", False, fmt="0.00")
line("sCmin", "C_min", "", "W/K", "", "=MIN([sCh],[sCc])", False, fmt="0.00")
line("scr", "c", "", "–", "", "=[sCmin]/MAX([sCh],[sCc])", False, fmt="0.0000")
line("seps", "Required effectiveness", "ε", "–", "", "=[sQ]/([sCmin]*([Thi]-[Tci]))", False, fmt="0.0000")
line("sNTU", "Required NTU (counter flow)", "NTU", "–", "ln[(ε−1)/(εc−1)]/(c−1)", "=LN(([seps]-1)/([seps]*[scr]-1))/([scr]-1)", False, fmt="0.000")
line("sL", "Required core length", "L", "m", "NTU·C_min/UA′  (hx_sim.py: 0.0766 m)", "=[sNTU]*[sCmin]/[sUAp]", False, fmt="0.0000", kind="key")
line("sLrel", "Core length relative to the D3 tube length", "", "–", "", "=[sL]/[d3L]", False, fmt="0.0%", kind="key")

# README additions
rd = wb["README"]
rd["A2"] = ("Group: Mini-Project Report Spring 2026 8 · v5 built 17 Oct 2026 (v4 + HX-v2 gyroid-lattice enhanced design) "
            "· Recalculates live in Excel (no macros).")
rd.insert_rows(13, 2)
rd["A13"] = ("HXv2_Gyroid: the enhanced design. 3D-printed gyroid-lattice cartridge rated by effectiveness-NTU with "
             "CFD-based lattice f and Nu, its pressure drop, a check against hx_sim.py, the comparison with D3 and the "
             "core length needed for the D3 duty.")
rd["A14"] = ("Lattice_CFD: unit-cell CFD data of the gyroid labyrinth (f, Nu), the monotone-interpolation slopes, "
             "porosity corrections and the gyroid level-set geometry tables used by HXv2_Gyroid.")
for c in ("A13", "A14"):
    rd[c].font = Font(name="Arial", size=10)
    rd[c].alignment = Alignment(wrap_text=True, vertical="top")

wb.save(DST)
print("saved", DST, "rows on HXv2_Gyroid:", g.max_row)
