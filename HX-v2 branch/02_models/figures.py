"""Figures for the HX-v2 branch report (matplotlib, serif style matching the main report)."""
import json, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

ROOT = Path(__file__).parent
FIG = ROOT / "deliver/figures"
FIG.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9.5, "axes.grid": True,
                     "grid.alpha": 0.3, "axes.spines.top": False, "axes.spines.right": False})
COL = {"hairpin": "#7f7f7f", "coil": "#b07a2a", "flat": "#8fbf8f", "phe": "#2a7ab0", "tpms": "#c0392b"}

def fig_validation():
    v = {Path(f).stem: json.loads(Path(f).read_text()) for f in glob.glob(str(ROOT / "cfd/validation/*.json"))}
    res = [16, 32, 64]
    fRe = [v[f"pipe_res{r}"]["fRe"] for r in res]
    Nu = [v[f"pipe_res{r}"]["Nu"] for r in res]
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.7))
    ax[0].plot(res, fRe, "o-", color="k", label="voxel CFD, circular pipe")
    ax[0].axhline(64, color="C3", ls="--", label="exact 64")
    ax[0].set(xscale="log", xlabel="cells across diameter", ylabel="$f\\,Re$", xticks=res, xticklabels=res)
    ax[1].plot(res, Nu, "o-", color="k", label="voxel CFD, circular pipe")
    ax[1].axhline(48 / 11, color="C3", ls="--", label="exact 4.364")
    p = v.get("plates_ny32")
    if p:
        ax[0].text(0.97, 0.06, f"parallel plates (32 cells):\n$fRe$ = {p['fRe']:.2f} (exact 96)", transform=ax[0].transAxes,
                   fontsize=7, ha="right")
        ax[1].text(0.97, 0.45, f"parallel plates (32 cells):\nNu = {p['Nu']:.3f} (exact 8.235)", transform=ax[1].transAxes,
                   fontsize=7, ha="right")
    ax[1].set(xscale="log", xlabel="cells across diameter", ylabel="$Nu_{H1}$", xticks=res, xticklabels=res)
    for a in ax:
        a.legend(fontsize=7, frameon=False)
        a.minorticks_off()
    ax[0].set_title("(a) friction", fontsize=9); ax[1].set_title("(b) heat transfer", fontsize=9)
    fig.tight_layout(); fig.savefig(FIG / "fig_cfd_validation.png", dpi=200); plt.close(fig)

def fig_tpms(corr_fn=None):
    rows = []
    for f in glob.glob(str(ROOT / "cfd/tpms/*_N64.json")):
        rows += json.loads(Path(f).read_text())
    tr = []
    for f in glob.glob(str(ROOT / "cfd/tpms/transient_*.json")):
        tr += json.loads(Path(f).read_text())
    t0 = ROOT / "cfd/tpms/test_transient/transient_result.json"
    if t0.exists():
        tr.append(json.loads(t0.read_text()))
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
    mk = {("gyroid", 0.30): ("o", "#e67e22"), ("gyroid", 0.40): ("o", "#c0392b"), ("gyroid", 0.50): ("o", "#7b241c"),
          ("diamond", 0.40): ("D", "#2471a3")}
    for (kind, phi), (m, c) in mk.items():
        sel = [r for r in rows if r["kind"] == kind and abs(r["phi_target"] - phi) < 1e-6]
        if not sel:
            continue
        fl = {round(r["Re_target"]): r for r in sel}
        Re = np.array([fl[k]["Re"] for k in sorted(fl)]); f = np.array([fl[k]["f"] for k in sorted(fl)])
        ax[0].plot(Re, f, m, color=c, ms=4, label=f"{kind} $\\phi$={phi:.2f} (steady)")
        for Pr, fill in ((3.0, c), (7.0, "none")):
            s2 = sorted([r for r in sel if r["Pr"] == Pr], key=lambda r: r["Re"])
            if s2:
                ax[1].plot([r["Re"] for r in s2], [r["Nu"] for r in s2], m, color=c, mfc=fill, ms=4,
                           label=None)
    if tr:
        Re = np.array([t["Re"] for t in tr]); f = np.array([t["f"] for t in tr])
        ax[0].plot(Re, f, "^", color="k", ms=5, label="gyroid 0.40 transient (time-mean)")
        for Pr, fill in (("3.0", "k"), ("7.0", "none")):
            ax[1].plot(Re, [t["Nu_mean_flow"].get(Pr, np.nan) for t in tr], "^", color="k", mfc=fill, ms=5,
                       label="gyroid 0.40 transient (mean flow)" if Pr == "3.0" else None)
    if corr_fn:
        Rg = np.logspace(1, np.log10(700), 80)
        ax[0].plot(Rg, [corr_fn("f", R, 5.0) for R in Rg], "-", color="#c0392b", lw=1, label="design fit (gyroid)")
        for Pr, ls in ((3.0, "-"), (7.0, "--")):
            ax[1].plot(Rg, [corr_fn("Nu", R, Pr) for R in Rg], ls, color="#c0392b", lw=1)
    Rg = np.logspace(1, np.log10(700), 50)
    ax[0].plot(Rg, 64 / Rg, ":", color="grey", label="circular tube, laminar")
    ax[1].axhline(4.364, ls=":", color="grey", label="circular tube, laminar")
    ax[0].set(xscale="log", yscale="log", xlabel="$Re_{D_h}$", ylabel="Darcy $f$")
    ax[1].set(xscale="log", yscale="log", xlabel="$Re_{D_h}$", ylabel="$Nu_{D_h}$ (H1)", ylim=(3.5, 26))
    from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator
    ax[1].yaxis.set_major_locator(FixedLocator([4, 5, 6, 8, 10, 15, 20, 25]))
    ax[1].yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    ax[1].yaxis.set_minor_locator(NullLocator())
    ax[0].legend(fontsize=6, frameon=False, loc="lower left")
    ax[1].legend(fontsize=6, frameon=False, loc="upper left")
    ax[1].text(0.98, 0.15, "markers as in (a); filled Pr 3, open Pr 7\nlines: design basis, Pr 3 (solid), Pr 7 (dashed)",
               transform=ax[1].transAxes, ha="right", fontsize=6)
    ax[0].set_title("(a) friction factor", fontsize=9); ax[1].set_title("(b) Nusselt number", fontsize=9)
    fig.tight_layout(); fig.savefig(FIG / "fig_tpms_correlations.png", dpi=200); plt.close(fig)

def fig_pareto(curves, points, budget_kPa, fname="fig_pareto.png"):
    """curves: {label: (env_L list, eff list, colour)}; points: [(label, env_L, eff, marker, colour)]"""
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    for lab, (x, y, c) in curves.items():
        ax.plot(x, y, "-", color=c, lw=1.8, label=lab)
    for lab, x, y, m, c in points:
        ax.plot([x], [y], m, color=c, ms=8, mec="k", label=lab)
    ax.set(xscale="log", xlabel="envelope volume incl. headers/ports (L)", ylabel="effectiveness $\\varepsilon$",
           ylim=(0, 1.0), xlim=(0.2, 12))
    ax.set_xticks([0.25, 0.5, 1, 2, 5, 10]); ax.set_xticklabels(["0.25", "0.5", "1", "2", "5", "10"])
    ax.set_title(f"Best design per architecture, $\\Delta p \\leq$ {budget_kPa:g} kPa per stream (D3 duty)", fontsize=8.5)
    ax.text(0.99, 0.02, "gyroid front ends at ~0.65 L: smaller cores exceed Re 300 (limit of the CFD data)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5, color="#c0392b")
    ax.text(5.6, 0.77, "D3 points: actual $\\Delta p_c$ of\n76\u2013123 kPa, over the budget", fontsize=6.5, ha="center", va="bottom",
            color="#555555")
    fig.set_size_inches(6.6, 4.6)
    ax.legend(fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3)
    fig.tight_layout(); fig.savefig(FIG / fname, dpi=200); plt.close(fig)

def fig_resistances(items, fname="fig_resistance_breakdown.png"):
    """items: list of (label, R_hot, R_wall, R_cold) as fractions or K/W per unit duty; stacked horizontal bars."""
    fig, ax = plt.subplots(figsize=(6.4, 2.2))
    for i, (lab, rh, rw, rc) in enumerate(items):
        tot = rh + rw + rc
        ax.barh(i, rh / tot, color="#d35400", label="hot-side convection" if i == 0 else None)
        ax.barh(i, rw / tot, left=rh / tot, color="#7f8c8d", label="wall conduction" if i == 0 else None)
        ax.barh(i, rc / tot, left=(rh + rw) / tot, color="#2874a6", label="cold-side convection" if i == 0 else None)
        ax.text(1.01, i, f"$UA$ = {1 / tot:.0f} W/K", va="center", fontsize=8)
    ax.set_yticks(range(len(items))); ax.set_yticklabels([it[0] for it in items], fontsize=8)
    ax.set_xlim(0, 1.25); ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("share of total thermal resistance")
    ax.legend(fontsize=7, frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.45, 1.32))
    ax.invert_yaxis(); ax.grid(axis="y", visible=False)
    fig.tight_layout(); fig.savefig(FIG / fname, dpi=200); plt.close(fig)

def fig_profiles(designs, fname="fig_profiles.png"):
    """designs: list of (label, x/L array, Th, Tc, style)"""
    fig, ax = plt.subplots(figsize=(6.4, 3.0))
    for lab, xn, Th, Tc, ls in designs:
        ax.plot(xn, Th, ls, color="#c0392b", lw=1.4, label=f"{lab}: hot")
        ax.plot(xn, Tc, ls, color="#2471a3", lw=1.4, label=f"{lab}: cold")
    ax.set(xlabel="position along the flow length $x/L$ (hot enters at 0, cold at 1)", ylabel="T (°C)", xlim=(0, 1))
    ax.legend(fontsize=7, frameon=False, ncol=2)
    fig.tight_layout(); fig.savefig(FIG / fname, dpi=200); plt.close(fig)

def fig_header(res, R, Lh, fname="fig_header_distribution.png"):
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(width_ratios=[1.1, 1]))
    rc, zc, uz = res["rc"], res["zc"], res["uz"]
    um = np.sum(uz[-1] * rc) / np.sum(rc)
    im = ax[0].contourf(rc * 1e3, zc * 1e3, uz / um, levels=np.linspace(0, 2.0, 21), cmap="viridis", extend="both")
    ax[0].axhline(Lh * 1e3, color="w", ls="--", lw=0.8)
    ax[0].text(R * 1e3 * 0.98, Lh * 1e3 * 0.5, "ring inlet", color="w", ha="right", fontsize=7)
    ax[0].set(xlabel="r (mm)", ylabel="z (mm)", title="axial velocity / mean (cold labyrinth)")
    fig.colorbar(im, ax=ax[0], fraction=0.05)
    for zq, ls in ((0.0, "-"), (0.25, "--"), (0.5, ":"), (1.0, "-.")):
        jq = min(int((Lh + zq * R) / (zc[1] - zc[0])), len(zc) - 1)
        ax[1].plot(rc * 1e3, uz[jq] / um, ls, color="k", lw=1, label=f"{zq:.2f} R into the core")
    ax[1].set(xlabel="r (mm)", ylabel="$u_z / \\bar u_z$", ylim=(0.5, 2.0), title="profiles after the header zone")
    ax[1].legend(fontsize=7, frameon=False)
    for a in ax:
        a.title.set_fontsize(8.5)
    fig.tight_layout(); fig.savefig(FIG / fname, dpi=200); plt.close(fig)
