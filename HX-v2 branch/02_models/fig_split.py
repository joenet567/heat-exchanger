import numpy as np, json, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

a = 5.5; cA, cB = 0.3094, -0.7662; cS = 0.5404          # HX-v2 faces; symmetric 35 % sheet |F| < cS
RED, BLUE, WALL, INK, MUTED = '#d6453d', '#2a78d6', '#4a4a48', '#0b0b0b', '#52514e'
thr = json.load(open('/home/claude/hxv2/cfd/throat_table.json'))['gyroid']
def throat(phi):
    p = np.array(sorted(map(float, thr))); t = np.array([thr['%.2f' % q] for q in p])
    return a * np.interp(phi, p, t)

# check the fractions numerically on one cell
g = (np.arange(160) + 0.5) / 160 * 2 * np.pi
X, Y, Z = np.meshgrid(g, g, g, indexing='ij')
F3 = np.sin(X)*np.cos(Y) + np.sin(Y)*np.cos(Z) + np.sin(Z)*np.cos(X)
print('HX-v2  A %.3f wall %.3f B %.3f' % ((F3 > cA).mean(), ((F3 <= cA) & (F3 >= cB)).mean(), (F3 < cB).mean()))
print('sym    A %.3f wall %.3f B %.3f' % ((F3 > cS).mean(), (abs(F3) <= cS).mean(), (F3 < -cS).mean()))

n = 900; L = 2 * a
s = np.linspace(0, L, n); x, y = np.meshgrid(s, s)
z = 0.7
k = 2 * np.pi / a
F = np.sin(k*x)*np.cos(k*y) + np.sin(k*y)*np.cos(k*z) + np.sin(k*z)*np.cos(k*x)
cmap = ListedColormap([BLUE, WALL, RED])

plt.rcParams.update({'font.size': 8.5, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED})
fig = plt.figure(figsize=(7.0, 2.55))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.75], wspace=0.12, left=0.065, right=0.985, top=0.80, bottom=0.17)

def section(ax, lo, hi, title):
    lab = np.where(F > hi, 2, np.where(F < lo, 0, 1))
    ax.imshow(lab, origin='lower', extent=[0, L, 0, L], cmap=cmap, vmin=0, vmax=2, interpolation='nearest')
    ax.set_xticks([0, 5.5, 11]); ax.set_yticks([0, 5.5, 11]); ax.set_xticklabels(['0', '5.5', '11']); ax.set_yticklabels(['0', '5.5', '11'])
    ax.set_xlabel('x (mm)', labelpad=1); ax.set_title(title, fontsize=8.5, color=INK, pad=4)
    for sp in ax.spines.values(): sp.set_linewidth(0.6)

ax1 = fig.add_subplot(gs[0]); section(ax1, -cS, cS, '(a) Symmetric wall (MSLattice)')
ax1.set_ylabel('y (mm)', labelpad=1)
ax2 = fig.add_subplot(gs[1]); section(ax2, cB, cA, '(b) HX-v2 wall (offset)')
ax2.set_yticklabels([])
ax3pos = None

ax3 = fig.add_subplot(gs[2])
ax3.set_position([0.60, 0.17, 0.385, 0.63])
rows = [('Symmetric', 0.325, 0.35, 0.325, throat(0.325), throat(0.325)),
        ('HX-v2', 0.40, 0.35, 0.25, throat(0.40), throat(0.25))]
for i, (name, pa, pw, pb, ta, tb) in enumerate(rows):
    yv = 1 - i
    gap = 0.006
    ax3.barh(yv, pa - gap, left=0, color=RED, height=0.5)
    ax3.barh(yv, pw - gap, left=pa, color=WALL, height=0.5)
    ax3.barh(yv, pb, left=pa + pw, color=BLUE, height=0.5)
    ax3.text(pa / 2, yv, '%.3f' % pa if pa == 0.325 else '%.2f' % pa, ha='center', va='center', color='white', fontsize=8.5, fontweight='bold')
    ax3.text(pa + pw / 2, yv, '0.35', ha='center', va='center', color='white', fontsize=8.5)
    ax3.text(pa + pw + pb / 2, yv, '%.3f' % pb if pb == 0.325 else '%.2f' % pb, ha='center', va='center', color='white', fontsize=8.5, fontweight='bold')
    ax3.text(pa / 2, yv - 0.38, 'throat %.2f mm' % ta, ha='center', va='center', color=MUTED, fontsize=7.5)
    ax3.text(pa + pw + pb / 2, yv - 0.38, '%.2f mm' % tb, ha='center', va='center', color=MUTED, fontsize=7.5)
ax3.set_yticks([])
for yv, nm in ((1, 'Symmetric wall (MSLattice)'), (0, 'HX-v2 offset wall')):
    ax3.text(0, yv + 0.34, nm, ha='left', va='bottom', color=INK, fontsize=8.5)
ax3.set_xlim(0, 1); ax3.set_ylim(-0.6, 1.62)
ax3.set_xlabel('Volume fraction', labelpad=1)
ax3.set_title('(c) Volume split and smallest passage', fontsize=8.5, color=INK, pad=4)
for sp in ('top', 'right', 'left'): ax3.spines[sp].set_visible(False)
ax3.tick_params(axis='y', length=0)

# legend shared
from matplotlib.patches import Patch
fig.legend(handles=[Patch(color=RED, label='Wastewater channels'), Patch(color=WALL, label='316L wall'), Patch(color=BLUE, label='Clean-water channels')],
           loc='upper center', ncol=3, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 1.0), handlelength=1.2, columnspacing=1.5)
fig.savefig('fig_gyroid_split.png', dpi=300)
print('throats', [round(throat(p), 2) for p in (0.40, 0.25, 0.325)])
