"""Rebuild the Pareto and TPMS-correlation figures from saved results (no sweeps)."""
import json
from pathlib import Path
import figures, final_corr, arch_tpms as at
ROOT = Path(__file__).parent
o = json.loads((ROOT / "results/final_results.json").read_text())
labels = {"hairpin": "hairpin double pipe (optimised)", "coil": "helical coil double pipe (optimised, optimistic)",
          "flat": "flat-plate minichannels (b $\\geq$ 2 mm)", "phe": "chevron plate HX (Martin/VDI)",
          "tpms": "gyroid TPMS cartridge (this work, CFD)"}
curves = {labels[k]: ([b["env_L"] for b in o["fronts"][k]], [b["eff"] for b in o["fronts"][k]], figures.COL[k])
          for k in ("hairpin", "coil", "flat", "phe", "tpms")}
hp, cl, ch, hx = o["hairpin"], o["coil"]["low"], o["coil"]["high"], o["hx"]
pts = [("D3 hairpin (4.46 m, built)", hp["geo"]["envelope"] * 1e3, hp["clean"]["eff"], "s", "#7f7f7f"),
       ("D3 coil (low bound)", cl["geo"]["envelope"] * 1e3, cl["clean"]["eff"], "v", "#b07a2a"),
       ("D3 coil (high bound)", ch["geo"]["envelope"] * 1e3, ch["clean"]["eff"], "^", "#b07a2a"),
       ("HX-v2 (selected)", hx["geo"]["envelope"] * 1e3, hx["clean"]["eff"], "*", "#c0392b")]
figures.fig_pareto(curves, pts, o["selection"]["budget"] / 1e3)
final_corr.set_variant("design"); at._TAB.clear()
figures.fig_tpms(lambda key, Re, Pr: at.f_tpms("gyroid", Re, 0.40) if key == "f" else at.nu_tpms("gyroid", Re, Pr, 0.40))
print("figures rebuilt")
