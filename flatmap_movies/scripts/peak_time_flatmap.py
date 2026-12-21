"""Flatmap arrows of the significant contrast windows of one condition, colour = time of the window's peak.

One panel per band (Delta, Theta, Alpha). A window = consecutive significant cells of one connection (main selection,
contrast_dominant_*_cells.csv); it is drawn if the condition dominant at its peak (largest |contrast z|) is <cond>.
Arrow direction = that condition's flow at the peak; colour = peak time (0-1000 ms); width = |contrast z| at the peak.
A connection with two windows of the condition gets two arrows (the second with a stronger curve).

usage: FLATMAP_G2R=<mapping.csv> python peak_time_flatmap.py <out.svg|png> new|seen [recent_vs_old]
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.collections as mc
import matplotlib.patheffects as pe
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).parent))
import flatmap as F
from make_movie_helpers import ABBR, split_pair

out, COND = Path(sys.argv[1]), sys.argv[2]
RO = 'recent_vs_old' in sys.argv[3:]
LAB = {'new': 'Within day', 'seen': 'Between days'} if RO else {'new': 'New', 'seen': 'Seen before'}
CT = 'Within day vs Between days' if RO else 'New vs seen before'
FN = 'contrast_dominant_recent_minus_old_bonf3_fdranova_cells.csv' if RO else 'contrast_dominant_new_minus_seen_bonf3_fdranova_cells.csv'
BANDS = [('Delta', Path('nsd_connectivity/tables')), ('Theta', Path('nsd_connectivity/Theta/tables')), ('Alpha', Path('nsd_connectivity/Alpha/tables'))]
plt.rcParams['svg.fonttype'] = 'none'
F.place_subcortical((185, -150), (135, -150))
SUB_BOX = (110, -168, 100, 36)
CMAP = plt.get_cmap('plasma_r'); NORM = matplotlib.colors.Normalize(0, 1000)
TMAX = 6.0

def windows(d):
    d = d[d.sel].sort_values(['ROIs', 'Time']).assign(z=lambda x: x.est / x.spline_se)
    rows = []
    for r, g in d.groupby('ROIs'):
        run = np.r_[0, np.cumsum(np.diff(g.Time.values) > 0.032)]
        for _, h in g.groupby(run):
            k = h.z.abs().idxmax()
            a, b = split_pair(r)
            s, t = (a, b) if h.loc[k, 'dom_z'] > 0 else (b, a)
            rows.append(dict(pair=r, src=s, dst=t, dom=h.loc[k, 'dom'], peak_ms=h.loc[k, 'Time'] * 1000, z=abs(h.loc[k, 'z']),
                             start_ms=h.Time.min() * 1000, end_ms=h.Time.max() * 1000))
    return pd.DataFrame(rows)

face_reg = F.vreg[F.FACES_CTX[:, 0]]
e = np.vstack([F.FACES_CTX[:, [0, 1]], F.FACES_CTX[:, [1, 2]], F.FACES_CTX[:, [2, 0]]])
bnd = e[F.vlab[e[:, 0]] != F.vlab[e[:, 1]]]
rb = F.vreg[bnd[:, 0]] != F.vreg[bnd[:, 1]]
PW, PH, TOP, BOT = 4.6, 3.9, 0.6, 0.85
FW, FH = PW * 3, PH + TOP + BOT
fig = plt.figure(figsize=(FW, FH), dpi=200)
allw = []
for i, (band, T) in enumerate(BANDS):
    W = windows(pd.read_csv(T / FN))
    W = W[W.dom == COND].sort_values('z')
    allw.append(W.assign(band=band))
    ax = fig.add_axes([(i * PW + 0.05) / FW, (BOT + 0.05) / FH, (PW - 0.1) / FW, (PH - 0.35) / FH])
    used = {x for p in W.pair for x in split_pair(p)}
    fc = np.full((len(face_reg), 3), 0.92)
    ax.add_collection(mc.PolyCollection(F.XY[F.FACES_CTX], facecolors=fc, edgecolors='none', antialiased=False, zorder=0, rasterized=True))
    ax.add_collection(mc.LineCollection(F.XY[bnd[~rb]], colors='w', linewidths=0.2, alpha=.6, zorder=1, rasterized=True))
    ax.add_collection(mc.LineCollection(F.XY[bnd[rb]], colors='0.45', linewidths=0.4, zorder=1, rasterized=True))
    ax.add_patch(FancyBboxPatch(SUB_BOX[:2], SUB_BOX[2], SUB_BOX[3], boxstyle='round,pad=2', fc='0.97', ec='0.5', lw=0.6, ls='--', zorder=1))
    for r, xy in F.NODE.items():
        if r in F.SUBCORT:
            ax.plot(*xy, marker='s', ms=10, mfc=(.92, .92, .92), mec='0.3', mew=0.7, zorder=3)
        if r not in used:
            continue
        ax.plot(*xy, marker='o', ms=2.3, mfc='k', mec='w', mew=0.4, zorder=6)
        ax.text(xy[0], xy[1] + 5 + (4 if r in F.SUBCORT else 0), ABBR[r], ha='center', va='bottom', fontsize=5.5, zorder=7,
                path_effects=[pe.withStroke(linewidth=1.6, foreground='w')])
    seen_pairs = {}
    for x in W.itertuples():
        nth = seen_pairs.get(x.pair, 0); seen_pairs[x.pair] = nth + 1
        lw = 0.8 + 2.6 * min(x.z / TMAX, 1)
        ax.add_patch(FancyArrowPatch(F.NODE[x.src], F.NODE[x.dst], connectionstyle=f'arc3,rad={0.18 + 0.16 * nth:.2f}',
                                     arrowstyle=f'-|>,head_length={2.2 + lw:.1f},head_width={1.0 + lw * 0.6:.1f}',
                                     lw=lw, color=CMAP(NORM(x.peak_ms)), alpha=0.95, shrinkA=3, shrinkB=4, zorder=5,
                                     path_effects=[pe.withStroke(linewidth=lw + 0.8, foreground='w', alpha=0.6)]))
    ax.set_aspect('equal'); ax.axis('off')
    ax.set_xlim(F.xmin - 8, F.xmax + 8); ax.set_ylim(-172, F.ymax + 6)
    ax.set_title(band, fontsize=12, fontweight='bold', loc='left', pad=2)
    ax.text(1.0, 1.0, f'{len(W)} windows, {W.pair.nunique()} connections', transform=ax.transAxes, ha='right', va='bottom', fontsize=8, color='0.3')
fig.text(0.5, 1 - TOP / 2 / FH, f'{CT}: windows where {LAB[COND]} has the larger flow, coloured by time of peak', ha='center', va='center', fontsize=14)
cax = fig.add_axes([0.3, (BOT / 2 - 0.02) / FH, 0.4, 0.1 / FH])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=NORM, cmap=CMAP), cax=cax, orientation='horizontal')
cb.set_label('Peak time of the significant window (ms after image onset)', fontsize=9); cb.ax.tick_params(labelsize=8)
cb.ax.xaxis.set_label_position('top')
fig.text(0.01, 0.15 / FH, 'Arrow direction: flow of the stronger condition at the peak; width = |contrast z| at the peak', ha='left', fontsize=7, color='0.4')
fig.savefig(out, dpi=200)
pd.concat(allw).sort_values(['band', 'peak_ms']).to_csv(out.with_suffix('.csv'), index=False)
print('wrote', out, {w.band.iloc[0]: len(w) for w in allw if len(w)})
