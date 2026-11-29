"""Workbook v6 = v5 with one consistent minor-loss rule (matches hx_sim.py):
sum K per stream = 1.5 (entry/exit, headers) + 0.4 per 180-degree U-bend (R/D = 2.5).
Bends: rig 0 (straight sections); D3 4 (five 829 mm legs); D1/D2/D4 = ceil(L / L_pass) - 1 with 1 m legs.
usage: python3 patch_v6_minor_losses.py v5.xlsx v6.xlsx   (then recalculate)"""
import sys, math, openpyxl
src, dst = sys.argv[1], sys.argv[2]
wb = openpyxl.load_workbook(src)
ws = wb['Design_Sizing']
assert ws['A18'].value.startswith('Minor-loss sum, hot') and ws['A19'].value.startswith('Minor-loss sum, cold')
L_req = {'E': 0.9598, 'F': 4.0081, 'G': 11.6467, 'H': 4.4285, 'I': 16.7715}   # required lengths (unchanged by K)
bends = {'F': math.ceil(4.0081 / 1.0) - 1, 'G': math.ceil(11.6467 / 1.0) - 1, 'H': 4, 'I': math.ceil(16.7715 / 1.0) - 1}
for col, nb in bends.items():
    for row in (18, 19):
        ws[f'{col}{row}'].value = round(1.5 + 0.4 * nb, 2)
ws['D18'].value = '1.5 entry/exit + 0.4 per U-bend (R/D 2.5); rig 0 bends, D3 4 bends, D1/D2/D4 ceil(L/1 m) - 1'
ws['D19'].value = 'same rule as the hot side (annulus follows the same hairpin)'
# README: version line and the Design_Sizing description (case 0 = rig keeps its link to K_h_rig / K_c_rig)
rd = wb['README']
assert 'v5 built' in rd['A2'].value and rd['A12'].value.startswith('Design_Sizing')
rd['A2'].value = rd['A2'].value.replace('v5 built 17 Oct 2026', 'v6 17 Oct 2026: v5 with one minor-loss rule shared with hx_sim.py; v5 built 17 Oct 2026')
rd['A12'].value = rd['A12'].value.rstrip('.') + '. Minor losses: sum K = 1.5 + 0.4 per U-bend per stream (D3: 3.1), included in every pressure drop.'
wb.save(dst)
print({c: ws[f'{c}18'].value for c in 'EFGHI'}, rd['A2'].value[:120])
