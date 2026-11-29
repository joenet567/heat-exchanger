"""All three signed datasheet sets (transcribed 14 Oct 2026). Order: TH1,TH2,TH3,TC1,TC2,TC3, Vh_act, Vc_act.

S1a = Session 1, copy A: 'Project Handout_Double Pipe Heat Exchanger-4 (1).pdf' pp. 5, 6, 9
S1b = Session 1, copy B: 'Project_20Handout_Double_20Pipe_20Heat_20Exchanger-4.pdf' pp. 5, 6
S2  = Session 2 (teammate), photos Image.jpg (Exp 1) and Image 1.jpg (Exp 2), dated 14/9/2026, T_C4 = ambient.
      Exp 1: Table 1 parallel, Table 2 counter. Exp 2: Table 1 counter, Table 2 parallel (confirmed by Joe).
S1a and S1b are two copies of the same session; they differ only in S1a P8 T_C3 (35.9 vs 25.9) and C7 hot flow (3.70 vs 3.76).
"""
S1a = {
 "P1": (29.9, 28.9, 29.6, 18.9, 20.5, 19.7, 3.76, 3.11),
 "P2": (40.0, 38.0, 39.3, 18.9, 21.7, 20.4, 3.77, 2.99),
 "P3": (50.0, 46.8, 48.8, 19.6, 24.0, 21.8, 3.70, 2.94),
 "P4": (60.1, 55.5, 58.0, 20.4, 26.2, 23.3, 3.66, 3.13),
 "P5": (59.7, 54.5, 57.2, 18.8, 24.1, 21.8, 3.67, 3.99),
 "P6": (59.8, 55.3, 57.7, 18.8, 25.3, 22.4, 3.70, 2.94),
 "P7": (59.8, 56.0, 58.1, 18.8, 26.8, 23.2, 3.67, 2.07),
 "P8": (60.1, 57.3, 58.9, 18.9, 31.1, 35.9, 3.71, 0.94),
 "C1": (30.0, 29.0, 29.7, 18.9, 20.5, 19.7, 3.80, 3.10),
 "C2": (39.8, 37.7, 38.9, 18.9, 21.8, 20.3, 3.78, 3.11),
 "C3": (49.2, 45.9, 47.7, 18.9, 23.2, 21.1, 3.77, 3.05),
 "C4": (59.3, 54.9, 57.3, 18.9, 24.9, 21.9, 3.68, 2.94),
 "C5": (59.3, 54.5, 57.0, 18.8, 24.0, 21.3, 3.75, 3.75),
 "C6": (60.0, 55.5, 58.0, 18.8, 25.1, 22.0, 3.68, 2.85),
 "C7": (59.6, 55.7, 58.0, 18.8, 26.6, 22.9, 3.70, 2.16),
 "C8": (59.6, 56.0, 58.6, 18.9, 30.8, 25.4, 3.70, 0.96),
}
S1b = dict(S1a)
S1b["P8"] = (60.1, 57.3, 58.9, 18.9, 31.1, 25.9, 3.71, 0.94)
S1b["C7"] = (59.6, 55.7, 58.0, 18.8, 26.6, 22.9, 3.76, 2.16)
S2 = {
 "P1": (29.9, 28.9, 29.6, 19.1, 20.9, 19.8, 3.84, 3.00),
 "P2": (39.7, 37.6, 39.0, 19.6, 22.4, 21.1, 3.70, 3.17),
 "P3": (49.4, 46.4, 48.4, 19.8, 24.2, 22.2, 3.78, 2.97),
 "P4": (59.6, 55.1, 57.6, 20.1, 25.8, 23.1, 3.78, 3.17),
 "P5": (59.4, 54.5, 57.1, 19.0, 24.2, 21.8, 3.76, 3.86),
 "P6": (59.5, 55.1, 57.6, 19.0, 24.9, 22.3, 3.70, 3.08),
 "P7": (60.0, 56.2, 58.3, 19.0, 27.0, 23.4, 3.79, 2.04),
 "P8": (60.0, 57.3, 58.8, 19.1, 30.9, 25.8, 3.76, 1.03),
 "C1": (30.4, 29.3, 30.1, 19.1, 20.7, 19.9, 3.83, 3.02),
 "C2": (39.7, 37.5, 38.8, 19.1, 22.1, 20.6, 3.83, 3.02),
 "C3": (49.3, 46.0, 47.8, 19.1, 23.7, 21.4, 3.77, 2.99),
 "C4": (59.7, 54.9, 57.4, 19.1, 25.3, 22.2, 3.81, 3.03),
 "C5": (59.5, 54.4, 57.0, 19.0, 24.2, 21.5, 3.73, 3.98),
 "C6": (59.4, 54.8, 57.3, 19.0, 25.4, 22.1, 3.75, 3.08),
 "C7": (59.5, 55.7, 57.9, 19.0, 27.2, 23.3, 3.73, 1.92),
 "C8": (60.5, 57.6, 59.4, 19.1, 31.3, 25.5, 3.78, 1.03),
}
_s1 = lambda c1: {**{f"P{i}": 21.5 for i in range(1, 5)}, **{f"C{i}": c1 for i in range(1, 5)},
                   **{f"P{i}": 22.3 for i in range(5, 9)}, **{f"C{i}": 22.3 for i in range(5, 9)}}
AMB = {
 "S1a": _s1(21.8),   # Exp 1 counter: note 'T_c4 = 21.8' on p.9; Exp 2 page header 22.3 covers both tables
 "S1b": _s1(21.5),   # Exp 1 page header 21.5 covers both tables
 "S2": {"P1": 21.7, "P2": 21.9, "P3": 22.1, "P4": 22.3, "C1": 21.7, "C2": 21.8, "C3": 22.1, "C4": 22.4,
        "C5": 22.5, "C6": 22.5, "C7": 22.7, "C8": 22.9, "P5": 22.6, "P6": 22.8, "P7": 22.8, "P8": 23.1},
}
SETS = {"S1a": S1a, "S1b": S1b, "S2": S2}
DS_DESC = {
 "S1a": "Session 1, copy A (handout PDF '-4 (1)', pp. 5, 6, 9)",
 "S1b": "Session 1, copy B (handout PDF 'Project_20...-4', pp. 5, 6)",
 "S2": "Session 2, teammate's photographed sheets (Image.jpg, Image 1.jpg), T_C4 = ambient",
}

if __name__ == "__main__":
    from pathlib import Path
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm"})
    # U [W/(m^2 K)], order P1..P8, C1..C8 (from HX_Report.tex)
    model = [906, 921, 933, 963, 1110, 945, 860, 704, 908, 930, 942, 944, 1058, 937, 873, 707]
    s1b = [1575, 1484, 1624, 1765, 1965, 1755, 1516, 1139, 1554, 1599, 1670, 1661, 1826, 1666, 1560, 1303]
    s2 = [1721, 1646, 1643, 1775, 1895, 1696, 1527, 1163, 1580, 1685, 1728, 1825, 1942, 1831, 1500, 1208]
    xs = list(range(8)) + list(range(9, 17))
    fig, ax = plt.subplots(figsize=(10, 4.2))
    ax.plot(xs, model, ls="", marker="_", ms=14, mew=2.5, color="#b3b3b3", label="Analytical model")
    ax.plot(xs, s1b, ls="", marker="o", ms=6, color="#0000b3", label="Measured, session 1 (S1b)")
    ax.plot(xs, s2, ls="", marker="^", ms=7, color="#cc6600", label="Measured, session 2 (S2)")
    ax.set_xlim(-0.64, 16.64)
    ax.set_ylim(0, 2200)
    ax.set_xticks(xs, [f"P{i}" for i in range(1, 9)] + [f"C{i}" for i in range(1, 9)])
    ax.set_yticks(range(0, 2001, 500))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.tick_params(length=0)
    ax.set_ylabel("$U$ on 0.02 m$^2$ (W/(m$^2$K))")
    ax.grid(axis="y", color="grey", alpha=.4)
    ax.set_axisbelow(True)
    for sp in ax.spines.values():
        sp.set_color("grey")
        sp.set_linewidth(0.5)
    ax.text(3, 150, "Parallel flow", ha="center", va="center")
    ax.text(13, 150, "Counter flow", ha="center", va="center")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False)
    plt.tight_layout()
    plt.savefig(Path(__file__).with_name("labdata_all.png"), dpi=150)
    plt.show()
