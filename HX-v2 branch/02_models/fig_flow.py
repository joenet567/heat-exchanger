import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, FancyArrowPatch

RED, BLUE, METAL, LAT, INK, MUTED = '#d6453d', '#2a78d6', '#5c5b57', '#e4e2dc', '#0b0b0b', '#52514e'
plt.rcParams.update({'font.size': 6.6})
fig, ax = plt.subplots(figsize=(2.35, 4.05))
ax.set_aspect('equal'); ax.axis('off')

def mirror(pts):  # draw a half-profile polygon on both sides of the axis
    for s in (1, -1):
        ax.add_patch(Polygon([(s * r, z) for r, z in pts], closed=True, fc=METAL, ec='none', zorder=3))

# lattice zone (core + header zones), header zones a bit darker
ax.add_patch(Rectangle((-37.5, 37.5), 75, 317.5, fc=LAT, ec='none', zorder=1))
for z0 in (37.5, 336.25):
    ax.add_patch(Rectangle((-37.5, z0), 75, 18.75, fc='#d3d0c8', ec='none', zorder=1))
# housing (coordinates of the Fusion/SolidWorks model, mm)
mirror([(37.5, 56.25), (39, 56.25), (39, 336.25), (37.5, 336.25)])                       # shell
for zb in (36.0, 334.75):                                                                 # ring manifolds (C shape)
    z1 = zb + 21.75
    mirror([(37.5, zb), (47, zb), (47, z1), (37.5, z1), (37.5, z1 - 1.5), (45.5, z1 - 1.5), (45.5, zb + 1.5), (37.5, zb + 1.5)])
mirror([(7.5, 15), (9.225, 15), (39.225, 37.5), (37.5, 37.5)])                            # cones
mirror([(37.5, 355), (39.225, 355), (9.225, 377.5), (7.5, 377.5)])
mirror([(7.5, 0), (9.5, 0), (9.5, 15), (7.5, 15)])                                        # spigots
mirror([(7.5, 377.5), (9.5, 377.5), (9.5, 392.5), (7.5, 392.5)])
for zc in (46.875, 345.625):                                                              # side ports (+x only), section through the bore
    for s in (1, -1):
        ax.add_patch(Rectangle((45.5, zc + s * 7.5 - (2 if s < 0 else 0)), 16.5, 2, fc=METAL, ec='none', zorder=3))
    ax.add_patch(Rectangle((45.5, zc - 7.5), 1.6, 15, fc='white', ec='none', zorder=4))    # bore breaks into the ring
# skins (thin lines): end skins across the lattice ends, side bands at the header rims
for z in (37.5, 355):
    ax.plot([-37.5, 37.5], [z, z], color=RED, lw=1.4, zorder=5, solid_capstyle='butt')
for z0 in (37.5, 336.25):
    for s in (1, -1):
        ax.plot([s * 37.0, s * 37.0], [z0, z0 + 18.75], color=BLUE, lw=1.4, zorder=5, solid_capstyle='butt')

def arrow(p0, p1, c, lw=1.4, ms=7, ls='-'):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle='-|>', mutation_scale=ms, color=c, lw=lw, zorder=6, linestyle=ls, shrinkA=0, shrinkB=0))

# hot (wastewater): top spigot -> cone -> straight down the core -> bottom cone -> out
arrow((0, 440), (0, 384), RED)
for x in (-22, 0, 22):
    arrow((x, 300), (x, 250), RED, lw=1.1, ms=6)
    arrow((x, 150), (x, 100), RED, lw=1.1, ms=6)
arrow((0, 8), (0, -45), RED)
# cold (clean water): bottom side port -> ring -> up the core -> top ring -> top side port
arrow((108, 46.875), (52, 46.875), BLUE)
for x in (-11, 11):
    arrow((x, 175), (x, 225), BLUE, lw=1.1, ms=6)
    arrow((x, 70), (x, 120), BLUE, lw=1.1, ms=6)
    arrow((x, 275), (x, 325), BLUE, lw=1.1, ms=6)
arrow((52, 345.625), (108, 345.625), BLUE)

# labels
ax.text(4, 446, 'Hot in (wastewater)\n60 °C, 4 L/min', color=RED, ha='center', va='bottom', fontsize=6.6)
ax.text(4, -50, 'Hot out 31.8 °C', color=RED, ha='center', va='top', fontsize=6.6)
ax.text(66, 34, 'Cold in\n20 °C, 3 L/min', color=BLUE, ha='left', va='top', fontsize=6.6)
ax.text(66, 358, 'Cold out\n57.0 °C', color=BLUE, ha='left', va='bottom', fontsize=6.6)
def bracket(z0, z1, text):
    x = -52
    ax.plot([x + 3, x, x, x + 3], [z0, z0, z1, z1], color=MUTED, lw=0.6)
    ax.text(x - 3, (z0 + z1) / 2, text, ha='right', va='center', color=INK, fontsize=6.3, linespacing=1.1)
bracket(37.5, 56.25, 'header')
bracket(56.25, 336.25, 'gyroid\ncore\n280 mm\n\ncounter\nflow')
bracket(336.25, 355, 'header')
for zc, zt in ((26, -2), (366, 394)):
    ax.annotate('cone\nplenum', xy=(-26, zc), xytext=(-55, zt), ha='right', va='center', fontsize=6.3, color=INK,
                linespacing=1.1, arrowprops=dict(arrowstyle='-', color=MUTED, lw=0.6, shrinkA=1, shrinkB=0))
ax.annotate('ring\nmanifold', xy=(46, 22 + 36), xytext=(66, 95), ha='left', va='center', fontsize=6.0, color=MUTED,
            linespacing=1.1, arrowprops=dict(arrowstyle='-', color=MUTED, lw=0.6, shrinkA=1, shrinkB=0))
ax.set_xlim(-112, 130); ax.set_ylim(-75, 475)
fig.subplots_adjust(0, 0, 1, 1)
fig.savefig('fig_hxv2_flow.png', dpi=400)
