"""Single-panel movie of a contrast (New - seen before) with arrows oriented by the dominant condition.

Arrows = the contrast panel's selected connections (three_panel_spline_indep_new_minus_familiar_selected_cells.csv).
For each arrow (connection, time):
  - direction & colour: the condition (New or seen before) with the larger |spline z| on that connection at that
    time; teal = New, orange = seen before; arrowhead follows that condition's flow;
  - dotted line: New and seen before both significant on their own (|spline z| > 1.96) and flowing in opposite directions;
  - width: |contrast spline z| (difference).
Region colour: |contrast| region spline z (independence), sequential purple.

Spline z: New = predicted_gc / SE (SE from pointwise CI half-width / 1.96); seen before = familiar_spline.csv est/se.

Pairwise mode: add pair=New,Recent (or New,Old) cells=<movies/pairwise_contrast_cells_<band>.csv> bonf3 fdranova
(selection from pairwise_contrast_count.py; colours New teal, Recent red, Old gold).

usage: FLATMAP_G2R=<mapping.csv> python contrast_dominant_movie.py <data_dir> <tables_dir> <out.mp4> [new_vs_seen|recent_vs_old] [band label] [labels=A,B]
"""
import sys, subprocess, tempfile, shutil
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

data_dir, T, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
RO = len(sys.argv) > 4 and sys.argv[4] == 'recent_vs_old'
BAND = sys.argv[5] if len(sys.argv) > 5 else ''   # optional band label for the title
A_LAB, B_LAB = ('Recent', 'Old') if RO else ('New', 'Seen before')
TITLE = 'Recent \u2212 Old' if RO else 'New \u2212 seen before'
LABELS = next((x.split('=', 1)[1].split(',') for x in sys.argv[6:] if x.startswith('labels=')), None)
BONF = next((int(x[4:]) for x in sys.argv[6:] if x.startswith('bonf') and x[4:].isdigit()), 1)
if LABELS:   # custom condition names, e.g. labels=Within day,Between days
    A_LAB, B_LAB = LABELS
    TITLE = f'{A_LAB} \u2212 {B_LAB}'
PFX, CTAG = ('recent_vs_old_spline_indep', 'recent_minus_old') if RO else ('three_panel_spline_indep', 'new_minus_familiar')
if BONF > 1:
    PFX += f'_bonf{BONF}'
FDR_ANOVA = 'fdranova' in sys.argv[6:]
if FDR_ANOVA:
    PFX += '_fdranova'
Z, TMAX, NMAX = 1.959964, 6.0, 6.0
F.place_subcortical((185, -150), (135, -150))
SUB_BOX = (110, -168, 100, 36)
COL = {'new': '#01665e', 'seen': '#b35806'}
if RO:   # Within day (Recent) vs Between days (Old): both 'seen before', so two hues either side of its orange
    COL = {'new': '#b8251a', 'seen': '#d9a10a'}
_c = next((a.split('=', 1)[1].split(',') for a in sys.argv[4:] if a.startswith('colors=')), None)
if _c: COL = {'new': _c[0], 'seen': _c[1]}

# pair=A,B with cells=<pairwise_contrast_cells_<band>.csv> (from pairwise_contrast_count.py): pairwise contrast A - B
PAIR = next((x.split('=', 1)[1].split(',') for x in sys.argv[4:] if x.startswith('pair=')), None)
if PAIR:
    from make_movie_helpers import drop_short_region_runs, trim_region_edge_peaks
    CELLS = next(x.split('=', 1)[1] for x in sys.argv[4:] if x.startswith('cells='))
    A_LAB, B_LAB = LABELS or PAIR
    TITLE = f'{A_LAB} \u2212 {B_LAB}'
    _pc = {'New': '#01665e', 'Recent': '#b8251a', 'Old': '#d9a10a'}
    COL = {'new': _pc[PAIR[0]], 'seen': _pc[PAIR[1]]}
    if _c: COL = {'new': _c[0], 'seen': _c[1]}
    con = pd.read_csv(CELLS)
    con = con[con.contrast == f'{PAIR[0]} - {PAIR[1]}'].rename(columns={'Estimate': 'est', 'SE': 'spline_se'})
    con = con.drop(columns=['dom', 'dom_z'], errors='ignore').assign(t=lambda x: x.est / x.spline_se)
    x = con[['ROIs', 'Time', 'est', 'spline_se']].copy()
    x['A'] = x.ROIs.map(lambda q: split_pair(q)[0]); x['B'] = x.ROIs.map(lambda q: split_pair(q)[1])
    lg = pd.concat([x.assign(region=x.A, fe=x.est), x.assign(region=x.B, fe=-x.est)]).assign(v=lambda d: d.spline_se ** 2)
    nt = lg.groupby(['region', 'Time']).agg(m=('fe', 'mean'), vs=('v', 'sum'), n=('fe', 'count')).reset_index()
    nt['t'] = nt.m / (np.sqrt(nt.vs) / nt.n)
    reg = drop_short_region_runs(nt[['region', 'Time', 't', 'n']])
    reg = trim_region_edge_peaks(reg, ('region',), 0.0, 1.0)
else:
    con = pd.read_csv(T / f'{PFX}_{CTAG}_selected_cells.csv')   # t = contrast spline z
    reg = pd.read_csv(T / f'{PFX}_{CTAG}_region_netflow_stats.csv')
# only_pairs=<csv with a ROIs column>: keep only those connections (e.g. the pooled movie's), region colours recomputed
ONLY = next((x.split('=', 1)[1] for x in sys.argv[6:] if x.startswith('only_pairs=')), None)
if ONLY:
    from make_movie_helpers import drop_short_region_runs
    keep = set(pd.read_csv(ONLY).ROIs)
    con = con[con.ROIs.isin(keep)].copy()
    x = con[['ROIs', 'Time', 'est', 'spline_se']].copy()
    x['A'] = x.ROIs.map(lambda q: split_pair(q)[0]); x['B'] = x.ROIs.map(lambda q: split_pair(q)[1])
    lg = pd.concat([x.assign(region=x.A, fe=x.est), x.assign(region=x.B, fe=-x.est)]).assign(v=lambda d: d.spline_se ** 2)
    nt = lg.groupby(['region', 'Time']).agg(m=('fe', 'mean'), vs=('v', 'sum'), n=('fe', 'count')).reset_index()
    nt['t'] = nt.m / (np.sqrt(nt.vs) / nt.n)
    reg = drop_short_region_runs(nt[['region', 'Time', 't', 'n']])
sp = pd.read_csv(data_dir / 'ROIs_all_splines.csv', index_col=0)
def stage_z(stage):
    x = sp[sp.Memory_Stage == stage]
    return (x.predicted_gc / ((x.upper_ci - x.lower_ci) / (2 * Z))).set_axis(pd.MultiIndex.from_frame(x[['ROIs', 'Time']]))


if PAIR:
    zn, zf = stage_z(PAIR[0]), stage_z(PAIR[1])
elif RO:
    zn, zf = stage_z('Recent'), stage_z('Old')
else:
    zn = stage_z('New')
    fs = pd.read_csv(T / 'familiar_spline.csv')
    zf = (fs.est / fs.se).set_axis(pd.MultiIndex.from_frame(fs[['ROIs', 'Time']]))
con['z_new'] = [zn.get((r, t), np.nan) for r, t in zip(con.ROIs, con.Time)]
con['z_seen'] = [zf.get((r, t), np.nan) for r, t in zip(con.ROIs, con.Time)]
con['dom'] = np.where(con.z_new.abs() >= con.z_seen.abs(), 'new', 'seen')
con['dom_z'] = np.where(con.dom == 'new', con.z_new, con.z_seen)
# dotted only when both conditions are significant on their own (|z| > 1.96) and flow in opposite directions
con['flip'] = (np.sign(con.z_new) != np.sign(con.z_seen)) & (con.z_new.abs() > Z) & (con.z_seen.abs() > Z)
if PAIR:
    cells_out = T / f'contrast_dominant_{PAIR[0].lower()}_minus_{PAIR[1].lower()}_bonf3_fdranova_cells.csv'
else:
    cells_out = T / (('contrast_dominant_recent_minus_old' if RO else 'contrast_dominant_new_minus_seen') + (f'_bonf{BONF}' if BONF > 1 else '') + ('_fdranova' if FDR_ANOVA else '') + ('_onlypooled' if ONLY else '') + '_cells.csv')
con.to_csv(cells_out, index=False)
print(f"arrows {len(con)}: {A_LAB} dominant {int((con.dom == 'new').sum())}, {B_LAB} dominant "
      f"{int((con.dom == 'seen').sum())}, direction flipped between conditions {int(con.flip.sum())}")

pairs = {p: split_pair(p) for p in con.ROIs.unique()}
times = np.sort(pd.read_csv(T / 'familiar_spline.csv', usecols=['Time']).Time.unique())
acmap = matplotlib.colors.LinearSegmentedColormap.from_list('absP', plt.get_cmap('Purples')(np.linspace(0.18, 1, 256)))
anorm = matplotlib.colors.Normalize(0, NMAX)

fig = plt.figure(figsize=(12, 9.6), dpi=110)
ax = fig.add_axes([0.01, 0.135, 0.98, 0.80])
face_reg = F.vreg[F.FACES_CTX[:, 0]]
pc = mc.PolyCollection(F.XY[F.FACES_CTX], facecolors='0.92', edgecolors='none', antialiased=False, zorder=0)
ax.add_collection(pc)
e = np.vstack([F.FACES_CTX[:, [0, 1]], F.FACES_CTX[:, [1, 2]], F.FACES_CTX[:, [2, 0]]])
b = e[F.vlab[e[:, 0]] != F.vlab[e[:, 1]]]
rb = F.vreg[b[:, 0]] != F.vreg[b[:, 1]]
ax.add_collection(mc.LineCollection(F.XY[b[~rb]], colors='w', linewidths=0.25, alpha=.6, zorder=1))
ax.add_collection(mc.LineCollection(F.XY[b[rb]], colors='0.45', linewidths=0.55, zorder=1))
ax.add_patch(FancyBboxPatch(SUB_BOX[:2], SUB_BOX[2], SUB_BOX[3], boxstyle='round,pad=2', fc='0.97', ec='0.5',
                            lw=0.7, ls='--', zorder=1))
sub_marks = {}
for r, xy in F.NODE.items():
    if r in F.SUBCORT:
        sub_marks[r] = ax.plot(*xy, marker='s', ms=20, mfc='0.92', mec='0.3', mew=0.9, zorder=3)[0]
    ax.plot(*xy, marker='o', ms=4, mfc='k', mec='w', mew=0.6, zorder=6)
    ax.text(xy[0], xy[1] + 5 + (5 if r in F.SUBCORT else 0), ABBR[r], ha='center', va='bottom', fontsize=9, zorder=7,
            path_effects=[pe.withStroke(linewidth=2.5, foreground='w')])
ax.set_aspect('equal'); ax.axis('off')
ax.set_xlim(F.xmin - 8, F.xmax + 8); ax.set_ylim(-172, F.ymax + 6)
fig.text(0.5, 0.965, 'Net Granger causality: ' + TITLE + (f' \u2014 {BAND}' if BAND else ''), ha='center', fontsize=17)
ax.legend(handles=[Line2D([0], [0], color=COL['new'], lw=2.5, label=f'{A_LAB} has the larger flow'),
                   Line2D([0], [0], color=COL['seen'], lw=2.5, label=f'{B_LAB} has the larger flow'),
                   Line2D([0], [0], color='0.3', lw=2, ls=(0, (2, 1.5)), label='opposite directions, both conditions |z| > 1.96')],
          loc='lower left', fontsize=9, frameon=False, title='Arrow direction from', title_fontsize=9)
cax = fig.add_axes([0.71, 0.085, 0.21, 0.016])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=anorm, cmap=acmap), cax=cax, orientation='horizontal')
cb.set_label('Region |difference| (spline z)', fontsize=10); cb.ax.tick_params(labelsize=8)
cb.ax.xaxis.set_label_position('top')
fig.text(0.5, 0.02, f'Arrows: {TITLE} spline contrast' + (f' (p \u00d7 {BONF}, Bonferroni across contrasts' + (', FDR anova p < .05' if FDR_ANOVA else '') + ')' if BONF > 1 else (' (FDR anova p < .05)' if FDR_ANOVA else '')) + f'; width = |difference| (spline z, capped at 6); direction and '
         'colour from the condition with the larger |spline z|.\n' + ('' if (RO or PAIR) else 'Seen before = (Old + Recent)/2. ') + 'Region colour: size of the '
         'region’s difference over its arrowed connections (independence). Grey = no arrows.' + ('\nOnly connections shown in the pooled (all conditions) movie.' if ONLY else ''),
         ha='center', fontsize=8.5, color='0.3')
tax = fig.add_axes([0.05, 0.108, 0.45, 0.012])
tax.set_xlim(times[0], times[-1]); tax.set_ylim(0, 1); tax.set_yticks([]); tax.tick_params(labelsize=8)
tax.set_facecolor('0.92')
for sp_ in tax.spines.values(): sp_.set_visible(False)
tbar = tax.barh(0.5, 0, height=1, left=times[0], color='0.3')[0]
ttxt = fig.text(0.52, 0.114, '', fontsize=14, va='center', family='monospace')
cnt = ax.text(0.01, 0.99, '', transform=ax.transAxes, va='top', fontsize=10, color='0.3')

gc_ = {t: x for t, x in con.groupby('Time')}
gr = {t: x.set_index('region').t for t, x in reg.groupby('Time')}
tmp = Path(tempfile.mkdtemp())
for fi, t in enumerate(times):
    nt = gr.get(t, pd.Series(dtype=float))
    rc = {r: (np.array(acmap(anorm(min(abs(nt[r]), NMAX))))[:3] * 0.85 + 0.15 if r in nt.index
              else np.array([.92, .92, .92])) for r in F.REGIONS}
    fc = np.full((len(face_reg), 3), 0.92)
    for i, r in enumerate(F.REGIONS):
        fc[face_reg == i] = rc[r]
    pc.set_facecolors(fc)
    for r, mk in sub_marks.items():
        mk.set_markerfacecolor(rc[r])
    artists = []
    dd = gc_.get(t, con.iloc[:0]).assign(a=lambda x: x.t.abs()).sort_values('a')
    for r in dd.itertuples():
        a_, b_ = pairs[r.ROIs]
        if r.dom_z < 0:
            a_, b_ = b_, a_
        lw = 1.0 + 3.5 * min(abs(r.t) / TMAX, 1)
        ar = FancyArrowPatch(F.NODE[a_], F.NODE[b_], connectionstyle='arc3,rad=0.18',
                             arrowstyle=f'-|>,head_length={3 + lw:.1f},head_width={1.5 + lw * 0.6:.1f}',
                             lw=lw, color=COL[r.dom], alpha=0.95, shrinkA=4, shrinkB=6, zorder=5,
                             linestyle=(0, (2, 1.5)) if r.flip else '-')
        ax.add_patch(ar); artists.append(ar)
    cnt.set_text(f'{len(dd)} connections')
    tbar.set_width(t - times[0]); ttxt.set_text(f't = {t:.3f}')
    fig.savefig(tmp / f'f{fi:03d}.png', dpi=110)
    for a_ in artists: a_.remove()
subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', '4', '-i', str(tmp / 'f%03d.png'),
                '-vf', 'tpad=stop_mode=clone:stop_duration=2,pad=ceil(iw/2)*2:ceil(ih/2)*2',
                '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '18', str(out)], check=True)
shutil.copy(tmp / f'f{len(times) // 2:03d}.png', out.with_suffix('.png'))
print('wrote', out)
