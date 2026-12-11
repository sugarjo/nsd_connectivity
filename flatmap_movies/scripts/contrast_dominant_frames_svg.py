"""Selected frames of the New - seen before 'dominant condition' movie as one figure (SVG/PDF/PNG by extension).

Reads tables/contrast_dominant_new_minus_seen_cells.csv (written by contrast_dominant_movie.py) and
three_panel_spline_indep_new_minus_familiar_region_netflow_stats.csv. Same encoding as the movie:
arrow direction & colour from the condition with the larger |spline z| (teal = New, orange = seen before),
dotted = opposite directions in the two conditions, width = |difference|; regions = |difference| (purple).

usage: FLATMAP_G2R=<mapping.csv> python contrast_dominant_frames_svg.py <tables_dir> <out.svg> <t1,t2,...> (s) [new_vs_seen|recent_vs_old]
A frame can be a time window 'a-b' (s, edges included), e.g. 0.15-0.281: every connection significant at any time point
in the window is drawn once, at its peak (largest |difference|) within the window; region colour = max |z| in the window.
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

T, out = Path(sys.argv[1]), Path(sys.argv[2])
FRAMES = [tuple(float(y) for y in x.split('-')) if '-' in x else float(x) for x in sys.argv[3].split(',')]
RO = len(sys.argv) > 4 and sys.argv[4] == 'recent_vs_old'
BAND = sys.argv[5] if len(sys.argv) > 5 else ''
BONF = next((int(x[4:]) for x in sys.argv[6:] if x.startswith('bonf') and x[4:].isdigit()), 1)
SFX = f'_bonf{BONF}' if BONF > 1 else ''
if 'fdranova' in sys.argv[6:]:   # contrast connections restricted to FDR_anova.p < .05
    SFX += '_fdranova'
A_LAB, B_LAB = ('Recent', 'Old') if RO else ('New', 'Seen before')
TITLE = 'Recent \u2212 Old' if RO else 'New \u2212 seen before'
LABELS = next((a.split('=', 1)[1].split(',') for a in sys.argv[6:] if a.startswith('labels=')), None)
if LABELS:   # custom condition names, e.g. labels=Within day,Between days
    A_LAB, B_LAB = LABELS
    TITLE = f'{A_LAB} \u2212 {B_LAB}'
plt.rcParams['svg.fonttype'] = 'none'
# width_mm=<mm>: print-size figure (fonts/lines set for that size); used_labels: only label ROIs that have an arrow in that panel
WIDTH_MM = next((float(a.split('=', 1)[1]) for a in sys.argv[6:] if a.startswith('width_mm=')), None)
USED_LABELS = 'used_labels' in sys.argv[6:]
SMALL = WIDTH_MM is not None
def fs(big, small): return small if SMALL else big
F.place_subcortical((185, -150), (135, -150))
SUB_BOX = (110, -168, 100, 36)
TMAX = NMAX = 6.0
COL = {'new': '#01665e', 'seen': '#b35806'}
if RO:   # Within day (Recent) vs Between days (Old): both 'seen before', so two hues either side of its orange
    COL = {'new': '#b8251a', 'seen': '#d9a10a'}
_c = next((a.split('=', 1)[1].split(',') for a in sys.argv[4:] if a.startswith('colors=')), None)
if _c: COL = {'new': _c[0], 'seen': _c[1]}

con = pd.read_csv(T / (('contrast_dominant_recent_minus_old' if RO else 'contrast_dominant_new_minus_seen') + SFX + '_cells.csv'))
reg = pd.read_csv(T / (f'recent_vs_old_spline_indep{SFX}_recent_minus_old_region_netflow_stats.csv' if RO else
                       f'three_panel_spline_indep{SFX}_new_minus_familiar_region_netflow_stats.csv'))
pairs = {p: split_pair(p) for p in con.ROIs.unique()}
times = np.sort(pd.read_csv(T / 'familiar_spline.csv', usecols=['Time']).Time.unique())
acmap = matplotlib.colors.LinearSegmentedColormap.from_list('absP', plt.get_cmap('Purples')(np.linspace(0.18, 1, 256)))
anorm = matplotlib.colors.Normalize(0, NMAX)

face_reg = F.vreg[F.FACES_CTX[:, 0]]
e = np.vstack([F.FACES_CTX[:, [0, 1]], F.FACES_CTX[:, [1, 2]], F.FACES_CTX[:, [2, 0]]])
b = e[F.vlab[e[:, 0]] != F.vlab[e[:, 1]]]
rb = F.vreg[b[:, 0]] != F.vreg[b[:, 1]]

ncol = len(FRAMES) if len(FRAMES) <= 5 else 4
nrow = int(np.ceil(len(FRAMES) / ncol))
PW, PH, TOP, BOT = 4.6, 3.9, 0.6, (0.9 if ncol > 3 else 1.1)       # inches: panel width/height, title strip, legend strip
FW, FH = PW * ncol, PH * nrow + TOP + BOT
K = 1.0
if SMALL:   # scale the layout to the requested width; graphics scale K, fonts set explicitly
    S = WIDTH_MM / 25.4 / FW
    PW, PH, TOP, BOT = PW * S, PH * S, 0.3, 0.55
    FW, FH = PW * ncol, PH * nrow + TOP + BOT
    K = max(S, 0.42)
fig = plt.figure(figsize=(FW, FH), dpi=200)
for i, t0 in enumerate(FRAMES):
    r_, c_ = divmod(i, ncol)
    g, tt = (0.02, 0.16) if SMALL else (0.05, 0.35)
    ax = fig.add_axes([(c_ * PW + g) / FW, (BOT + (nrow - 1 - r_) * PH + g) / FH, (PW - 2 * g) / FW, (PH - tt) / FH])
    if isinstance(t0, tuple):   # window: union of connections, each drawn at its within-window peak
        w0, w1 = t0
        rw = reg[(reg.Time >= w0 - 2e-3) & (reg.Time <= w1 + 2e-3)]
        nt = rw.loc[rw.t.abs().groupby(rw.region).idxmax()].set_index('region').t
        cw = con[(con.Time >= w0 - 2e-3) & (con.Time <= w1 + 2e-3)]
        dd = cw.loc[cw.t.abs().groupby(cw.ROIs).idxmax()].assign(a=lambda x: x.t.abs()).sort_values('a')
        ttl = f'{w0 * 1000:.0f}\u2013{w1 * 1000:.0f} ms'
    else:
        t = times[np.argmin(np.abs(times - t0))]
        nt = reg[np.isclose(reg.Time, t)].set_index('region').t
        dd = con[np.isclose(con.Time, t)].assign(a=lambda x: x.t.abs()).sort_values('a')
        ttl = f'{t * 1000:.0f} ms'
    rc = {r: (np.array(acmap(anorm(min(abs(nt[r]), NMAX))))[:3] * 0.85 + 0.15 if r in nt.index
              else np.array([.92, .92, .92])) for r in F.REGIONS}
    fc = np.full((len(face_reg), 3), 0.92)
    for j, r in enumerate(F.REGIONS):
        fc[face_reg == j] = rc[r]
    ax.add_collection(mc.PolyCollection(F.XY[F.FACES_CTX], facecolors=fc, edgecolors='none', antialiased=False,
                                        zorder=0, rasterized=True))
    ax.add_collection(mc.LineCollection(F.XY[b[~rb]], colors='w', linewidths=0.2 * K, alpha=.6, zorder=1, rasterized=True))
    ax.add_collection(mc.LineCollection(F.XY[b[rb]], colors='0.45', linewidths=0.4 * K, zorder=1, rasterized=True))
    ax.add_patch(FancyBboxPatch(SUB_BOX[:2], SUB_BOX[2], SUB_BOX[3], boxstyle='round,pad=2', fc='0.97', ec='0.5',
                                lw=0.6 * K, ls='--', zorder=1))
    used = {x for q in dd.ROIs for x in pairs[q]}
    for r, xy in F.NODE.items():
        if r in F.SUBCORT:   # always drawn; grey without label when it has no arrow (used_labels)
            ax.plot(*xy, marker='s', ms=10 * K, mfc=rc[r] if not (USED_LABELS and r not in used) else (.92, .92, .92), mec='0.3', mew=0.7 * K, zorder=3)
        if USED_LABELS and r not in used:
            continue
        ax.plot(*xy, marker='o', ms=2.3 * K, mfc='k', mec='w', mew=0.4 * K, zorder=6)
        # print size: put crowded neighbours' labels beside the node instead of above
        side = {'paraIC': 'right', 'TP': 'left', 'IPS': 'left', 'ANG': 'right', 'pSMG': 'right', 'aSMG': 'left', 'aIC': 'below',
                'aOP': 'right', 'pIC': 'left', 'TPOJ': 'left', 'TE1': 'left', 'VLPFC': 'right'}.get(ABBR[r]) if SMALL else None
        if side == 'below':
            ax.text(xy[0], xy[1] - 4, ABBR[r], ha='center', va='top', fontsize=fs(5.5, 4),
                    zorder=7, path_effects=[pe.withStroke(linewidth=1.6 * max(K, 0.6), foreground='w')])
            continue
        if side:
            ax.text(xy[0] + (-4 if side == 'right' else 4), xy[1], ABBR[r], ha=side, va='center', fontsize=fs(5.5, 4),
                    zorder=7, path_effects=[pe.withStroke(linewidth=1.6 * max(K, 0.6), foreground='w')])
            continue
        ax.text(xy[0], xy[1] + 5 + (4 if r in F.SUBCORT else 0), ABBR[r], ha='center', va='bottom', fontsize=fs(5.5, 4),
                zorder=7, path_effects=[pe.withStroke(linewidth=1.6 * max(K, 0.6), foreground='w')])
    for r in dd.itertuples():
        a_, b_ = pairs[r.ROIs]
        if r.dom_z < 0:
            a_, b_ = b_, a_
        lw = (0.7 + 2.6 * min(abs(r.t) / TMAX, 1)) * K
        ax.add_patch(FancyArrowPatch(F.NODE[a_], F.NODE[b_], connectionstyle='arc3,rad=0.18',
                                     arrowstyle=f'-|>,head_length={2.2 + lw:.1f},head_width={1.0 + lw * 0.6:.1f}',
                                     lw=lw, color=COL[r.dom], alpha=0.95, shrinkA=3 * K, shrinkB=4 * K, zorder=5,
                                     linestyle=(0, (2, 1.5)) if r.flip else '-'))
    ax.set_aspect('equal'); ax.axis('off')
    ax.set_xlim(F.xmin - (2 if SMALL else 8), F.xmax + (2 if SMALL else 8)); ax.set_ylim(-172, F.ymax + 6)
    ax.set_title(ttl, fontsize=fs(12, 7), fontweight='bold', loc='left', pad=2)
    ax.text(1.0, 1.0, f'{len(dd)} connections', transform=ax.transAxes, ha='right', va='bottom', fontsize=fs(8, 5.5),
            color='0.3')

fig.text(0.5, 1 - TOP / 2 / FH, 'Net Granger causality: ' + TITLE + (f' \u2014 {BAND}' if BAND else ''), ha='center', va='center', fontsize=fs(16, 8))
fig.legend(handles=[Line2D([0], [0], color=COL['new'], lw=2.5 * K, label=f'{A_LAB} has the larger flow'),
                    Line2D([0], [0], color=COL['seen'], lw=2.5 * K, label=f'{B_LAB} has the larger flow'),
                    Line2D([0], [0], color='0.3', lw=2 * K, ls=(0, (2, 1.5)), label='opposite directions, both conditions |z| > 1.96')],
           loc='center', bbox_to_anchor=(0.3, BOT / 2 / FH), ncol=3 if ncol > 3 else 1, fontsize=fs(10 if ncol > 3 else 8, 5.5), frameon=False, handlelength=fs(2, 2.2),
           title='Arrow direction from', title_fontsize=fs(10, 6))
cax = fig.add_axes([0.62, (BOT / 2 - 0.1) / FH, 0.3, 0.06 / FH] if SMALL else [0.66, (BOT / 2 - 0.05) / FH, 0.22, 0.12 / FH])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=anorm, cmap=acmap), cax=cax, orientation='horizontal')
cb.set_label('Region |difference| (spline z)', fontsize=fs(10, 6)); cb.ax.xaxis.set_label_position('top')
cb.ax.tick_params(labelsize=fs(8, 5), width=0.5 * K, length=3 * K); cb.outline.set_linewidth(0.6 * K)
fig.savefig(out, dpi=200)
print('wrote', out)
