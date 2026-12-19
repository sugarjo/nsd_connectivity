"""Flatmap arrows of the time-course clusters (from cluster_contrast_full_timecourse.py / cluster_contrast_timecourses.py csv).

Panel 1: all significant connections, arrow colour = cluster; then one panel per cluster.
Arrow direction and line style from the stronger condition at the connection's strongest significant cell
(solid = New / Within day, dashed = Seen before / Between days); width = |contrast z| at that cell.
In the cluster panels the regions joined by that cluster's arrows are tinted with the cluster colour.
Colours match the cluster heatmap figures (tab10, C1 = blue, C2 = orange, ...).

usage: FLATMAP_G2R=<mapping.csv> python cluster_flatmap.py <cluster.csv> <out.svg|png> <title> [recent_vs_old]
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.collections as mc
import matplotlib.patheffects as pe
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).parent))
import flatmap as F
from make_movie_helpers import ABBR, split_pair

csv, out, TITLE = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
RO = 'recent_vs_old' in sys.argv[4:]
LAB = ('Within day', 'Between days') if RO else ('New', 'Seen before')
plt.rcParams['svg.fonttype'] = 'none'
F.place_subcortical((185, -150), (135, -150))
SUB_BOX = (110, -168, 100, 36)
CC = plt.get_cmap('tab10')
TMAX = 6.0
U = pd.read_csv(csv)
U['unit'] = 'connections' if 'n_windows' in U else 'windows'
INV = {ABBR[r]: r for r in F.REGIONS}
INV.update({'S1': next((r for r in F.REGIONS if ABBR[r] == 'S1'), 'S1')})
def node(x):   # csv holds the original ROI name (src/dst) - map through split_pair of the pair to be safe
    return x
pk = 'cluster_peak_ms' if 'cluster_peak_ms' in U else None
clusters = sorted(U.cluster.unique())
cpk = {c: (f"{U[U.cluster == c][pk].iloc[0]:.0f} ms" if pk else U[U.cluster == c].cluster_peak.iloc[0] if 'cluster_peak' in U
           else f"{U[U.cluster == c].peak_ms.median():.0f} ms") for c in clusters}

face_reg = F.vreg[F.FACES_CTX[:, 0]]
e = np.vstack([F.FACES_CTX[:, [0, 1]], F.FACES_CTX[:, [1, 2]], F.FACES_CTX[:, [2, 0]]])
b = e[F.vlab[e[:, 0]] != F.vlab[e[:, 1]]]
rb = F.vreg[b[:, 0]] != F.vreg[b[:, 1]]

panels = [None] + clusters
ncol = 3 if len(panels) in (3, 5, 6) else min(len(panels), 4)
nrow = int(np.ceil(len(panels) / ncol))
PW, PH, TOP, BOT = 4.6, 3.9, 0.6, 0.8
FW, FH = PW * ncol, PH * nrow + TOP + BOT
fig = plt.figure(figsize=(FW, FH), dpi=200)
for i, c in enumerate(panels):
    r_, c_ = divmod(i, ncol)
    ax = fig.add_axes([(c_ * PW + 0.05) / FW, (BOT + (nrow - 1 - r_) * PH + 0.05) / FH, (PW - 0.1) / FW, (PH - 0.35) / FH])
    dd = U if c is None else U[U.cluster == c]
    used = set()
    for q in dd.pair:
        used.update(split_pair(q))
    tint = np.array(CC(c - 1)[:3]) * 0.35 + 0.65 if c is not None else None
    rc = {r: (tint if (c is not None and r in used) else np.array([.92, .92, .92])) for r in F.REGIONS}
    fc = np.full((len(face_reg), 3), 0.92)
    for j, r in enumerate(F.REGIONS):
        fc[face_reg == j] = rc[r]
    ax.add_collection(mc.PolyCollection(F.XY[F.FACES_CTX], facecolors=fc, edgecolors='none', antialiased=False, zorder=0, rasterized=True))
    ax.add_collection(mc.LineCollection(F.XY[b[~rb]], colors='w', linewidths=0.2, alpha=.6, zorder=1, rasterized=True))
    ax.add_collection(mc.LineCollection(F.XY[b[rb]], colors='0.45', linewidths=0.4, zorder=1, rasterized=True))
    ax.add_patch(FancyBboxPatch(SUB_BOX[:2], SUB_BOX[2], SUB_BOX[3], boxstyle='round,pad=2', fc='0.97', ec='0.5', lw=0.6, ls='--', zorder=1))
    for r, xy in F.NODE.items():
        if r in F.SUBCORT:
            ax.plot(*xy, marker='s', ms=10, mfc=rc[r], mec='0.3', mew=0.7, zorder=3)
        if r not in used:
            continue
        ax.plot(*xy, marker='o', ms=2.3, mfc='k', mec='w', mew=0.4, zorder=6)
        ax.text(xy[0], xy[1] + 5 + (4 if r in F.SUBCORT else 0), ABBR[r], ha='center', va='bottom', fontsize=5.5, zorder=7,
                path_effects=[pe.withStroke(linewidth=1.6, foreground='w')])
    for x in dd.sort_values('peak_z').itertuples():
        a_, b_ = split_pair(x.pair)
        s, t = (a_, b_) if ABBR[a_] == x.src or a_ == x.src else (b_, a_)
        lw = 0.7 + 2.6 * min(x.peak_z / TMAX, 1)
        ax.add_patch(FancyArrowPatch(F.NODE[s], F.NODE[t], connectionstyle='arc3,rad=0.18',
                                     arrowstyle=f'-|>,head_length={2.2 + lw:.1f},head_width={1.0 + lw * 0.6:.1f}',
                                     lw=lw, color=CC(x.cluster - 1), alpha=0.95, shrinkA=3, shrinkB=4, zorder=5,
                                     linestyle='-' if x.cond == 'new' else (0, (2.2, 1.4))))
    ax.set_aspect('equal'); ax.axis('off')
    ax.set_xlim(F.xmin - 8, F.xmax + 8); ax.set_ylim(-172, F.ymax + 6)
    if c is None:
        ax.set_title('All clusters', fontsize=12, fontweight='bold', loc='left', pad=2)
    else:
        nn, ns = int((dd.cond == 'new').sum()), int((dd.cond == 'seen').sum())
        ax.set_title(f'C{c} (peak {cpk[c]})' if 'cluster_peak' in U else f'C{c} (peak ~{cpk[c]})', fontsize=12, fontweight='bold', loc='left', pad=2, color=CC(c - 1))
        ax.text(1.0, 1.0, f'{len(dd)} {U.unit.iloc[0]}: {LAB[0]} {nn}, {LAB[1]} {ns}', transform=ax.transAxes, ha='right', va='bottom', fontsize=7.5, color='0.3')
    if c is None:
        ax.text(1.0, 1.0, f'{len(dd)} {U.unit.iloc[0]}', transform=ax.transAxes, ha='right', va='bottom', fontsize=8, color='0.3')

fig.text(0.5, 1 - TOP / 2 / FH, TITLE, ha='center', va='center', fontsize=15)
h1 = [Line2D([0], [0], color=CC(c - 1), lw=2.5, label=f'C{c}') for c in clusters]
fig.legend(handles=h1, loc='center', bbox_to_anchor=(0.25, BOT / 2 / FH), ncol=len(h1), fontsize=9, frameon=False,
           title='Arrow colour = time-course cluster', title_fontsize=9)
fig.legend(handles=[Line2D([0], [0], color='0.3', lw=2, label=f'{LAB[0]} stronger'),
                    Line2D([0], [0], color='0.3', lw=2, ls=(0, (2.2, 1.4)), label=f'{LAB[1]} stronger')],
           loc='center', bbox_to_anchor=(0.72, BOT / 2 / FH), ncol=2, fontsize=9, frameon=False,
           title='Direction and line style: condition at the strongest significant time point; width = |contrast z|', title_fontsize=8)
fig.savefig(out, dpi=200)
print('wrote', out)
