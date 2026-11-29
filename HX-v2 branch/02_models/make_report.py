"""Generate the HX-v2 branch report (LaTeX -> PDF), the optional section for the main report, the design spec,
the CFD summary, the print notes and the README from results/final_results.json and the CFD result files.
Numbers are never typed by hand: every <<key>> in report_text.py is filled from here."""
import json, glob, re, subprocess, shutil
import numpy as np
from pathlib import Path
import hxlib, arch_tpms as at, final_corr, select_design as sd
from hxlib import props, DUTY

ROOT = Path(__file__).parent
D = ROOT / "deliver"
o = json.loads((ROOT / "results/final_results.json").read_text())
hx, hxe, hd3, hs, hp, phe = o["hx"], o["hx_expected"], o["hx_d3duty"], o["hx_std"], o["hairpin"], o["phe"]
cl, ch = o["coil"]["low"], o["coil"]["high"]
sel = o["selection"]
LAT = sel["lattice"]
g = hx["geo"]
val = {Path(f).stem: json.loads(Path(f).read_text()) for f in glob.glob(str(ROOT / "cfd/validation/*.json"))}
def cfd(name):
    return json.loads((ROOT / f"cfd/tpms/{name}.json").read_text())
G40, G96, G40c = cfd("gyroid_phi0.40_N64"), cfd("gyroid_phi0.40_N96"), cfd("gyroid_phi0.40_N40")
D40 = cfd("diamond_phi0.40_N64")
TR = json.loads((ROOT / "cfd/tpms/transient_gyroid_phi0.40_N48.json").read_text())
T150 = json.loads((ROOT / "cfd/tpms/test_transient/transient_result.json").read_text())
T150a = json.loads((ROOT / "cfd/tpms/test_transient/transient_result_window1.json").read_text())
tr = sorted(TR + [T150], key=lambda t: t["Re"])
def pick(rows, Re, Pr):
    return [r for r in rows if abs(r["Re_target"] - Re) < 1 and r["Pr"] == Pr][0]
def f1(x, n=1): return f"{x:.{n}f}"
def kpa(x): return f"{x / 1e3:.2f}"
def pct(x): return f"{100 * x:.0f}"
fr = o["fronts"]
def front_at(k, v):
    c = [b for b in fr[k] if b["env_L"] <= v + 1e-9]
    return max(c, key=lambda b: b["eff"])["eff"] if c else None
def fmt_eff(x): return "--" if x is None else f"{x:.2f}"

S = {}
S["D"] = f1(sel["D"] * 1e3, 0); S["L"] = f1(sel["L"] * 1e3, 0); S["a"] = f1(LAT["a"] * 1e3, 1)
S["phiA"] = f"{LAT['phiA']:.2f}"; S["phiB"] = f"{LAT['phiB']:.2f}"; S["env_cap"] = f"{sel['env_cap'] * 1e3:.2f}"
designs = (("hx", hx), ("hxe", hxe), ("hd3", hd3), ("hs", hs), ("hp", hp), ("phe", phe), ("cl", cl), ("ch", ch))
for k, src in designs:
    c = src["clean"]
    S[k + "_eff"] = f"{c['eff']:.3f}"; S[k + "_Q"] = f"{c['Q'] / 1e3:.2f}"; S[k + "_Tho"] = f1(c["Th_out"])
    S[k + "_Tco"] = f1(c["Tc_out"]); S[k + "_dph"] = kpa(c["dp_h"]); S[k + "_dpc"] = kpa(c["dp_c"])
    S[k + "_W"] = f"{c['W_pump']:.3f}" if c["W_pump"] < 1 else f"{c['W_pump']:.1f}"
    S[k + "_UA"] = f1(c["UA"], 0); S[k + "_NTU"] = f"{c['NTU']:.2f}"
    S[k + "_feff"] = f"{src['fouled']['eff']:.3f}"; S[k + "_fQ"] = f"{src['fouled']['Q'] / 1e3:.2f}"
    S[k + "_Reh"] = f1(c["Re_h"], 0); S[k + "_Rec"] = f1(c["Re_c"], 0)
    S[k + "_hh"] = f1(c["h_h"], 0); S[k + "_hc"] = f1(c["h_c"], 0)
    S[k + "_Sdt"] = f"{c['S_gen_dT']:.3f}"; S[k + "_Sdp"] = f"{c['S_gen_dp'] * 1e3:.2f}"
S["hp_Qw"] = f1(hp["clean"]["Q"], 0); S["hp_Tho2"] = f"{hp['clean']['Th_out']:.2f}"
S["Qmax"] = f"{hx['clean']['Q'] / hx['clean']['eff'] / 1e3:.2f}"
S["pinch"] = f1(DUTY["Thi"] - hx["clean"]["Tc_out"])
S["n_cells"] = f"{np.pi / 4 * sel['D'] ** 2 * sel['L'] / LAT['a'] ** 3:,.0f}".replace(",", "")[:-2] + "00"
# geometry
S["hx_env"] = f"{g['envelope'] * 1e3:.2f}"; S["hx_mass"] = f"{g['mass']:.1f}"; S["hx_A"] = f"{g['A']:.2f}"
S["hx_Ltot"] = f1(g["L_total"] * 1e3, 0); S["hx_Ltotp"] = f1(g["L_total"] * 1e3 + 30, 0); S["hx_Dout"] = f1(g["D_outer"] * 1e3, 0)
S["tmin"] = f"{g['t_min'] * 1e3:.2f}"; S["teff"] = f"{g['t_eff'] * 1e3:.2f}"; S["phiW"] = f"{g['phiW']:.2f}"
S["DhA"] = f"{g['DhA'] * 1e3:.2f}"; S["DhB"] = f"{g['DhB'] * 1e3:.2f}"
S["thrA"] = f"{g['min_passage_hot'] * 1e3:.2f}"; S["thrB"] = f"{g['min_passage_cold'] * 1e3:.2f}"; S["Lhdr"] = f1(g["L_hdr"] * 1e3)
S["hd3_L"] = f1(hd3["L_core"] * 1e3, 0); S["hd3_env"] = f"{hd3['geo']['envelope'] * 1e3:.2f}"; S["hd3_mass"] = f"{hd3['geo']['mass']:.1f}"
S["hs_D"] = f1(hs["D_core"] * 1e3, 1); S["hs_L"] = f1(hs["L_core"] * 1e3, 0); S["hs_Ltot"] = f1(hs["geo"]["L_total"] * 1e3 + 30, 0)
S["hs_env"] = f"{hs['geo']['envelope'] * 1e3:.2f}"; S["hs_mass"] = f"{hs['geo']['mass']:.1f}"
S["hp_env"] = f"{hp['geo']['envelope'] * 1e3:.2f}"; S["hp_mass"] = f"{hp['geo']['mass']:.1f}"
coil_env = np.pi / 4 * 0.18 ** 2 * 0.202
S["coil_env"] = f"{coil_env * 1e3:.2f}"
S["phe_env"] = f"{phe['geo']['envelope'] * 1e3:.2f}"; S["phe_mass"] = f"{phe['geo']['mass']:.1f}"
pp = phe["params"]
S["phe_desc"] = (f"{2 * pp['n']} channels, {pp['W'] * 1e3:.0f}~mm $\\times$ {pp['Lp'] * 1e3:.0f}~mm plates, "
                 f"{pp['b'] * 1e3:.0f}~mm gap, {pp['chevron']:.0f}$^\\circ$ chevron")
# comparisons
Qh, Qx, Qe = hp["clean"]["Q"], hx["clean"]["Q"], hxe["clean"]["Q"]
S["dQ"] = f"{(Qx / Qh - 1) * 100:.0f}"; S["dQe"] = f"{(Qe / Qh - 1) * 100:.0f}"
S["dUA"] = f"{hx['clean']['UA'] / hp['clean']['UA']:.1f}"; S["Wratio"] = f"{hp['clean']['W_pump'] / hx['clean']['W_pump']:.0f}"
S["envratio"] = f"{g['envelope'] / coil_env * 100:.0f}"
S["coil_dQlo"] = f"{(cl['clean']['Q'] / Qh - 1) * 100:.1f}"; S["coil_dQhi"] = f"{(ch['clean']['Q'] / Qh - 1) * 100:.1f}"
S["coil_dpc"] = f"{(0.5 * (cl['clean']['dp_c'] + ch['clean']['dp_c']) / hp['clean']['dp_c'] - 1) * 100:.0f}"
S["beta_hp"] = f"{hp['geo']['A_o'] / hp['geo']['envelope']:.0f}"; S["beta_hx"] = f"{g['A'] / g['envelope']:.0f}"
S["hd3_pct_hp"] = f"{hd3['geo']['envelope'] / hp['geo']['envelope'] * 100:.0f}"
S["hd3_pct_coil"] = f"{hd3['geo']['envelope'] / coil_env * 100:.0f}"
sg = lambda c: c["S_gen_dT"] + c["S_gen_dp"]
S["sgen_ratio"] = f"{sg(hx['clean']) / sg(hp['clean']) * 100:.0f}"
S["d_eff_phe"] = f"{hx['clean']['eff'] - phe['clean']['eff']:.2f}"
S["lam"] = f"{o['lambda_axial']:.1e}".replace("e-0", "\\times10^{-").replace("e-", "\\times10^{-") + "}"
# header
pr = o["header"]["profiles"]
S["hdr_dp"] = f1(o["header"]["dp_header"], 0)
S["cov0"] = f"{pr['0.00R']['cov'] * 100:.0f}"; S["cov25"] = f"{pr['0.25R']['cov'] * 100:.1f}"; S["cov50"] = f"{pr['0.50R']['cov'] * 100:.1f}"
# re-rate the selected cartridge for the mid-length quantities
final_corr.set_variant("design"); at._TAB.clear()
cart = at.tpms_cartridge(LAT["kind"], LAT["a"], LAT["phiA"], LAT["phiB"], sel["D"], sel["L"])
r = hxlib.rate_fast(sel["L"], cart["hot"], cart["cold"], cart["Rw"], dp_minor=cart["dp_minor"])
S["u_h"] = f"{r['hot_mid']['u'] * 100:.1f}"; S["u_c"] = f"{r['cold_mid']['u'] * 100:.1f}"
S["hdr_allow"] = f1(0.5 * r["cold_mid"]["dpdx"] * sel["D"] / 2 * max(1.0, sel["D"] / (4 * g["L_hdr"])), 0)
rho_h = props(DUTY["Thi"])[0]
u_port = DUTY["Vh"] / 6e4 / (np.pi * 0.015 ** 2 / 4)
q_port = 0.5 * rho_h * u_port ** 2
S["port_ratio"] = f"{(hx['clean']['dp_h'] - 1.5 * q_port) / q_port:.0f}"
# resistance shares
Rh, Rw_, Rc = 1 / (r["hot_mid"]["hP"] * sel["L"]), cart["Rw"] / sel["L"], 1 / (r["cold_mid"]["hP"] * sel["L"])
tot = Rh + Rw_ + Rc
S["res_hx_h"], S["res_hx_w"], S["res_hx_c"] = pct(Rh / tot), pct(Rw_ / tot), pct(Rc / tot)
# lattice alternatives (same envelope cap)
def best(a, pA, pB):
    b = sd.refine(dict(a=a, phiA=pA, phiB=pB), budget=sel["budget"], V_cap=sel["env_cap"], H_cap=None)
    gg = at.sheet("gyroid", pA, pB)
    return b[3], gg["t_min"] * a, gg["throatA"] * a
e5, t5, th5 = best(5.0e-3, 0.45, 0.30)
e30, t30, _ = best(LAT["a"], LAT["phiA"], 0.30)
S["eff_a5"] = f"{e5:.3f}"; S["tmin_a5"] = f"{t5 * 1e3:.2f}"; S["eff_pB30"] = f"{e30:.3f}"; S["tmin_pB30"] = f"{t30 * 1e3:.2f}"
# sensitivity
sv = o["sensitivity"]
S["nu08"] = f"{sv['Nu x0.8']['eff']:.3f}"; S["nu12"] = f"{sv['Nu x1.2']['eff']:.3f}"
lab = {"Nu x0.8": "lattice $Nu \\times 0.8$", "Nu x1.2": "lattice $Nu \\times 1.2$", "f x0.7": "lattice $f \\times 0.7$",
       "f x1.5": "lattice $f \\times 1.5$", "hot flow 3 L/min": "hot flow \\SI{3}{\\litre\\per\\minute}",
       "hot flow 5 L/min": "hot flow \\SI{5}{\\litre\\per\\minute}", "cold flow 2 L/min": "cold flow \\SI{2}{\\litre\\per\\minute}",
       "cold flow 4 L/min": "cold flow \\SI{4}{\\litre\\per\\minute}", "hot inlet 40 C": "hot inlet \\SI{40}{\\celsius}",
       "hot inlet 80 C": "hot inlet \\SI{80}{\\celsius}", "fouled (R''f 0.0004 + 0.0001)": "fouled (Table~\\ref{tab:rules})"}
rows = []
for k, v in sv.items():
    dp = f"{v['dp_h'] / 1e3:.2f} / {v['dp_c'] / 1e3:.2f}" if "dp_h" in v else "--"
    rows.append(f"{lab.get(k, k)} & {v['eff']:.3f} & {v['Q'] / 1e3:.2f} & {dp} \\\\")
S["sens_rows"] = "\n".join(rows)
poly = o["polymer"]
S["poly120"] = f"{poly['display size, L_core 120 mm']['Q'] / 1e3:.1f}"; S["poly120e"] = f"{poly['display size, L_core 120 mm']['eff']:.2f}"
# CFD validation
p32 = val["plates_ny32"]; S["pl_fRe"] = f"{p32['fRe']:.2f}"; S["pl_Nu"] = f"{p32['Nu']:.3f}"
for res in (16, 32, 64):
    S[f"pi{res}_fRe"] = f"{val[f'pipe_res{res}']['fRe']:.2f}"; S[f"pi{res}_Nu"] = f"{val[f'pipe_res{res}']['Nu']:.3f}"
for tag, rows_ in (("40", G40c), ("64", G40), ("96", G96)):
    S[f"g{tag}_f"] = f"{pick(rows_, 35, 3.0)['f']:.3f}"; S[f"g{tag}_N3"] = f"{pick(rows_, 35, 3.0)['Nu']:.3f}"
    S[f"g{tag}_N7"] = f"{pick(rows_, 35, 7.0)['Nu']:.3f}"; S[f"g{tag}_cells"] = f"{pick(rows_, 35, 3.0)['Ncells'] / 1e3:.0f}"
rel = lambda a, b: f"{(a / b - 1) * 100:+.1f}"
S["gN_df"] = rel(pick(G96, 35, 3.0)["f"], pick(G40, 35, 3.0)["f"])
S["gN_dNu3"] = rel(pick(G96, 35, 3.0)["Nu"], pick(G40, 35, 3.0)["Nu"])
S["gN_dNu7"] = rel(pick(G96, 35, 7.0)["Nu"], pick(G40, 35, 7.0)["Nu"])
for Re in (35, 60):
    gy, di = pick(G40, Re, 7.0), pick(D40, Re, 7.0)
    S[f"gd{Re}_f"] = f"{(di['f'] / gy['f'] - 1) * 100:+.0f}"; S[f"gd{Re}_Nu"] = f"{(di['Nu'] / gy['Nu'] - 1) * 100:+.0f}"
nu_r = [pick(D40, Re, Pr)["Nu"] / pick(G40, Re, Pr)["Nu"] - 1 for Re in (10, 20, 35, 60) for Pr in (3.0, 7.0)]
f_r = [1 - pick(D40, Re, 3.0)["f"] / pick(G40, Re, 3.0)["f"] for Re in (10, 20, 35, 60)]
def _rng(Re):
    v = [pick(D40, Re, Pr)["Nu"] / pick(G40, Re, Pr)["Nu"] - 1 for Pr in (3.0, 7.0)]
    return f"{100 * min(v):.0f}--{100 * max(v):.0f}"
S["gd10_Nu"], S["gd60_Nu"] = _rng(10), _rng(60)
fr_hi = [1 - pick(D40, Re, 3.0)["f"] / pick(G40, Re, 3.0)["f"] for Re in (35, 60)]
S["gd_f_hi"] = f"{100 * min(fr_hi):.0f}--{100 * max(fr_hi):.0f}"
S["gd10_f"] = f"{(pick(D40, 10, 3.0)['f'] / pick(G40, 10, 3.0)['f'] - 1) * 100:+.0f}"
t100 = [t for t in tr if abs(t["Re"] - 100) < 5][0]; t300 = [t for t in tr if abs(t["Re"] - 300) < 10][0]
S["nu_ratio100_3"] = f"{t100['Nu_mean_flow']['3.0'] / (48 / 11):.1f}"; S["nu_ratio100_7"] = f"{t100['Nu_mean_flow']['7.0'] / (48 / 11):.1f}"
S["snap_gain300"] = f"{(np.mean(t300['Nu_snapshots']['3.0']) / t300['Nu_mean_flow']['3.0'] - 1) * 100:.0f}"
S["t150a_f"] = f"{T150a['f']:.2f}"; S["tr150_f2"] = f"{T150['f']:.2f}"
S["tr150_N1"] = f"{T150a['Nu_mean_flow']['3.0']:.1f}"; S["tr150_N2"] = f"{T150['Nu_mean_flow']['3.0']:.1f}"
notes = {100: "$48^3$", 150: "$64^3$, extended run", 300: "$48^3$"}
def nkey(Re): return 100 if Re < 120 else (150 if Re < 200 else 300)
S["tr_rows"] = "\n".join(
    f"{t['Re']:.0f} & {t['f']:.2f} & {100 * t['grad_cov']:.1f} & {t['Nu_mean_flow']['3.0']:.1f} / {t['Nu_mean_flow']['7.0']:.1f} & "
    f"{np.mean(t['Nu_snapshots']['3.0']):.1f} / {np.mean(t['Nu_snapshots']['7.0']):.1f} & {notes[nkey(t['Re'])]} \\\\" for t in tr)
S["tr_md"] = "\n".join(
    f"| {t['Re']:.0f} | {t['f']:.2f} | {100 * t['grad_cov']:.1f} % | {t['Nu_mean_flow']['3.0']:.1f} / {t['Nu_mean_flow']['7.0']:.1f} | "
    f"{np.mean(t['Nu_snapshots']['3.0']):.1f} / {np.mean(t['Nu_snapshots']['7.0']):.1f} |" for t in tr)
S["st_rows"] = "\n".join(
    f"{pick(G40, Re, 3.0)['Re']:.0f} & {pick(G40, Re, 3.0)['f']:.2f} & {pick(G40, Re, 3.0)['fRe']:.0f} & "
    f"{pick(G40, Re, 3.0)['Nu']:.2f} / {pick(G40, Re, 7.0)['Nu']:.2f} & {pick(D40, Re, 3.0)['f']:.2f} & "
    f"{pick(D40, Re, 3.0)['Nu']:.2f} / {pick(D40, Re, 7.0)['Nu']:.2f} \\\\" for Re in (10, 20, 35, 60))
cg_ = o["corr"]["design"]["gyroid"]
S["fit_f"] = f"f = \\frac{{{cg_['f40'][0]:.1f}}}{{Re}} + {cg_['f40'][1]:.2f}\\,Re^{{{cg_['f40'][2]:.3f}}}"
S["fit_Nu"] = (f"Nu = \\left[{cg_['Nu40'][0]:.2f}^3 + \\left({cg_['Nu40'][1]:.3f}\\,Re^{{{cg_['Nu40'][2]:.3f}}}"
               f"Pr^{{{cg_['Nu40'][3]:.3f}}}\\right)^3\\right]^{{1/3}}")
S["f40_c"] = ", ".join(f"{v:.4g}" for v in cg_["f40"]); S["Nu40_c"] = ", ".join(f"{v:.4g}" for v in cg_["Nu40"])
S["fit_ef"] = f"{100 * cg_['max_err_f']:.0f}"; S["fit_eN"] = f"{100 * cg_['max_err_Nu']:.0f}"; S["fit_rN"] = f"{100 * cg_['rms_err_Nu']:.0f}"
# Pareto table at fixed envelopes
labels = (("hairpin", "Hairpin double pipe"), ("coil", "Helical coil double pipe (optimistic annulus)"),
          ("flat", "Flat-plate minichannels"), ("phe", "Chevron plate exchanger"), ("tpms", "\\textbf{Gyroid lattice cartridge}"))
vols = (1.0, 2.0, g["envelope"] * 1e3, coil_env * 1e3)
S["pareto_rows"] = "\n".join(f"{lab_} & " + " & ".join(fmt_eff(front_at(k, v)) for v in vols) + " \\\\" for k, lab_ in labels)
# print models
mesh = json.loads((D / "05_cad_print/mesh_info.json").read_text())
bb = np.array(mesh["cutaway"]["bbox_mm"])
S["disp_W"] = f1(bb[1][0] - bb[0][0], 0); S["disp_D"] = f1(bb[1][1] - bb[0][1], 0); S["disp_H"] = f1(bb[1][2] - bb[0][2], 0)
S["cut_faces"] = f"{mesh['cutaway']['faces'] / 1e6:.1f}"; S["cut_3mf"] = f"{mesh['cutaway']['3mf_MB']:.0f}"
S["cut_dvol"] = f"{mesh['cutaway']['volume_change_pct']:+.2f}"
S["light_faces"] = f"{mesh['cutaway_light']['faces'] / 1e3:.0f}"
S["light_wt"] = "watertight" if mesh["cutaway_light"]["watertight"] else "not watertight (view/CAD reference only)"
bd = np.array(mesh["demonstrator_hot_side_red"]["bbox_mm"])
S["demo_size"] = " × ".join(f1(v, 0) for v in (bd[1] - bd[0]))

def md(t):
    return re.sub(r"(\d)--(\d)", "\\1\u2013\\2", t)

def fill(t):
    for k, v in S.items():
        t = t.replace(f"<<{k}>>", str(v))
    left = re.findall(r"<<\w+>>", t)
    if left:
        raise ValueError(f"unfilled: {sorted(set(left))}")
    return t

if __name__ == "__main__":
    import report_text as RT
    rep = D / "06_report"
    rep.mkdir(parents=True, exist_ok=True)
    (rep / "HXv2_branch_report.tex").write_text(fill(RT.REPORT))
    (rep / "HXv2_section_for_main_report.tex").write_text(fill(RT.SECTION))
    (D / "04_design").mkdir(exist_ok=True)
    (D / "04_design/HXv2_design_spec.md").write_text(md(fill(RT.SPEC)))
    (D / "03_cfd").mkdir(exist_ok=True)
    (D / "03_cfd/CFD_summary.md").write_text(md(fill(RT.CFD)))
    (D / "05_cad_print/PRINT_NOTES.md").write_text(md(fill(RT.PRINT)))
    (D / "README.md").write_text(md(fill(RT.README)))
    for f in glob.glob(str(D / "figures/*.png")):
        shutil.copy(f, rep / Path(f).name)
    for _ in range(2):
        rr = subprocess.run(["pdflatex", "-interaction=nonstopmode", "HXv2_branch_report.tex"], cwd=rep,
                            capture_output=True, text=True)
    log = (rep / "HXv2_branch_report.log").read_text(errors="ignore")
    errs = [l for l in log.splitlines() if l.startswith("!")]
    warn = [l for l in log.splitlines() if "undefined" in l.lower() or "Overfull" in l]
    print("pdflatex rc", rr.returncode, "| pdf:", (rep / "HXv2_branch_report.pdf").exists(), "| errors:", errs[:5])
    print("warnings:", warn[:12])
    for f in rep.glob("*.png"):
        f.unlink()
    for ext in ("aux", "log", "out"):
        p = rep / f"HXv2_branch_report.{ext}"
        if p.exists():
            p.unlink()
