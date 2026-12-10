"""Single-panel, stage-independent movie.

Raw data: per subject, GC (weights-weighted mean over Glasser pairs) averaged over the three
memory stages; then t across subjects (pair level for arrows, region net flow for colours).
Arrows: connections passing the QC'd spline selection (simultaneous band excludes 0, sign agrees
with raw grand mean, >=3 consecutive time points; file hybrid_qc_selected_cells.csv) in >=1
stage at that time point. Arrow shade = number of stages (1/2/3). Region colour uses only
the arrowed connections.

usage: python make_pooled_movie.py <data_dir> <rawstats_dir> <out.mp4>
"""
import sys, subprocess, tempfile, shutil
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.collections as mc
import matplotlib.patheffects as pe
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).parent))
import flatmap as F
from make_movie_helpers import ABBR, split_pair, drop_short_region_runs, trim_arrow_edge_peaks, trim_region_edge_peaks

data_dir, stats_dir, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
F.place_subcortical((185, -150), (135, -150))
SUB_BOX = (110, -168, 100, 36)


def ttest(df, keys, col):
    g = df.groupby(keys)[col]
    o = g.agg(mean='mean', sd='std', n='count').reset_index()
    o['se'] = o.sd / np.sqrt(o.n)
    o['t'] = (o['mean'] / o.se).where(o.se > 0)
    o['p'] = 2 * stats.t.sf(o.t.abs(), o.n - 1)
    return o


# ---------- pooled subject-level data ----------
d = pd.read_csv(data_dir / 'ROIs_all_data_used.csv', index_col=0)
d = d[d.Time <= 1 + 1e-9]
d['wg'] = d.gc_values * d.weights
s = d.groupby(['ROIs', 'Memory_Stage', 'Time', 'subjID'])[['wg', 'weights']].sum()
subj = (s.wg / s.weights).rename('gc').reset_index()
MODE = sys.argv[4] if len(sys.argv) > 4 else 'any_stage'   # any_stage | pooled_spline | new_vs_familiar
VALUES = sys.argv[5] if len(sys.argv) > 5 else 'raw'      # raw | spline | spline_indep (pooled_spline only)
SPL = MODE == 'pooled_spline' and VALUES in ('spline', 'spline_indep')
SFX = '_' + VALUES if SPL else ''
NVF = MODE == 'new_vs_familiar'
if NVF:   # per subject: New - (Old + Recent) / 2
    w_ = subj.pivot_table(index=['ROIs', 'Time', 'subjID'], columns='Memory_Stage', values='gc')
    pooled = (w_['New'] - (w_['Old'] + w_['Recent']) / 2).rename('gc').reset_index()
else:
    pooled = subj.groupby(['ROIs', 'Time', 'subjID']).gc.mean().reset_index()   # mean over 3 stages
pair_t = ttest(pooled, ['ROIs', 'Time'], 'gc')

POOLED_SPLINE = MODE in ('pooled_spline', 'new_vs_familiar')
PREFIX = 'new_vs_familiar' if NVF else 'pooled'
MIN_RUN = int(__import__('os').environ.get('MIN_RUN', 3))   # min consecutive significant time points per connection
if POOLED_SPLINE:
    # ---------- selection: pooled spline (mean of 3 stage curves), simultaneous band with max stage crit ----------
    P = pd.read_csv(stats_dir / f'{PREFIX}_spline.csv')
    a = pair_t.merge(P[['ROIs', 'Time', 'pooled_gc', 'sig_max', 'se']].rename(columns={'se': 'spline_se'}),
                     on=['ROIs', 'Time'], how='inner', validate='1:1')
    a['spline_sign'] = np.sign(a.pooled_gc)
    a['disagree'] = np.sign(a.t) != a.spline_sign
    n0 = int(a.sig_max.sum())
    a['sel'] = a.sig_max & ~a.disagree
    n1 = int(a.sel.sum())
    step = np.diff(np.sort(a.Time.unique())).min()
    a = a.sort_values(['ROIs', 'Time']).reset_index(drop=True)
    new_run = (~a.sel.shift(fill_value=False)) | (a.ROIs != a.ROIs.shift()) | (a.Time.diff() > step * 1.5)
    run_id = (new_run & a.sel).cumsum().where(a.sel)
    a['sel'] = a.sel & (run_id.map(run_id.value_counts()) >= MIN_RUN)
    arr = a[a.sel].copy()
    EDGE = MODE == 'pooled_spline'          # edge-peak trimming (not used for the contrast mode)
    if EDGE:
        T0, T1 = a.Time.min(), a.Time.max()
        arr = trim_arrow_edge_peaks(arr, ['ROIs'], 'pooled_gc', 'spline_se', T0, T1)
    arr['nst'] = 3                     # uniform (dark) arrows in this mode
    arr['disagree'] = False
    arr.to_csv(stats_dir / f'{PREFIX}_spline{SFX}_selected_cells.csv', index=False)
    print(f'pooled spline: significant {n0} -> sign-agree {n1} -> run>={MIN_RUN}: {len(arr)} time points, '
          f'{arr.ROIs.nunique()} connections; per frame median {arr.groupby("Time").size().median():.0f}')
else:
    # ---------- selection: QC'd spline cells, any stage ----------
    k = pd.read_csv(stats_dir / 'hybrid_qc_selected_cells.csv')
    sel = k.groupby(['ROIs', 'Time']).agg(nst=('panel', 'nunique'), spline_sign=('predicted_gc', lambda x: np.sign(x).mean()),
                                           stages=('panel', lambda x: '+'.join(sorted(x)))).reset_index()
    assert (sel.spline_sign.abs() == 1).all(), 'sign conflict across stages'
    arr = pair_t.merge(sel, on=['ROIs', 'Time'], how='inner')
    arr['disagree'] = np.sign(arr.t) != arr.spline_sign
    arr.to_csv(stats_dir / 'pooled_selected_cells.csv', index=False)
    print(f'arrows total {len(arr)}; pooled raw direction disagrees with spline in {arr.disagree.sum()}')

pairs = {p: split_pair(p) for p in pooled.ROIs.unique()}
pooled['A'] = pooled.ROIs.map(lambda p: pairs[p][0])
pooled['B'] = pooled.ROIs.map(lambda p: pairs[p][1])
long = pd.concat([pooled.assign(region=pooled.A, flow=pooled.gc), pooled.assign(region=pooled.B, flow=-pooled.gc)])
long = long.merge(arr[['ROIs', 'Time']], on=['ROIs', 'Time'], how='inner')
per_subj = long.groupby(['region', 'Time', 'subjID']).flow.mean().reset_index()
net = ttest(per_subj, ['region', 'Time'], 'flow')
net = drop_short_region_runs(net[(net.n >= 2) & net.t.notna()])   # same-sign runs >= 3 time points
if SPL:
    # display values from the pooled spline: arrows z = estimate / SE; regions from the arrowed connections' splines
    arr['t_raw'] = arr.t
    arr['t'] = arr.pooled_gc / arr.spline_se
    k_ = arr.copy()
    k_['A'] = k_.ROIs.map(lambda q: pairs[q][0]); k_['B'] = k_.ROIs.map(lambda q: pairs[q][1])
    lg_ = pd.concat([k_.assign(region=k_.A, fz=k_.t, fe=k_.pooled_gc), k_.assign(region=k_.B, fz=-k_.t, fe=-k_.pooled_gc)])
    lg_['v'] = lg_.spline_se ** 2
    g_ = lg_.groupby(['region', 'Time'])
    if VALUES == 'spline_indep':   # z of mean signed estimate, SE assuming independent connections
        net = g_.agg(m=('fe', 'mean'), vs=('v', 'sum'), n=('fe', 'count')).reset_index()
        net['t'] = net.m / (np.sqrt(net.vs) / net.n)
    else:                          # mean signed z (descriptive)
        net = g_.agg(t=('fz', 'mean'), n=('fz', 'count')).reset_index()
    net = drop_short_region_runs(net)
if POOLED_SPLINE and EDGE:
    net = trim_region_edge_peaks(net, ('region',), T0, T1)
net.to_csv(stats_dir / ('new_vs_familiar_region_netflow_stats.csv' if NVF else f'pooled{SFX}_region_netflow_stats.csv'), index=False)

# ---------- figure ----------
TMAX, NMAX = (6.0, 6.0) if SPL else (10.0, 5.0)   # spline z runs on a narrower range than raw t
nnorm = matplotlib.colors.TwoSlopeNorm(0, -NMAX, NMAX)
ncmap = plt.get_cmap('RdBu_r')
SHADE = {1: ('0.62', 0.55), 2: ('0.33', 0.8), 3: ('0.05', 0.95)}
times = np.sort(pair_t.Time.unique())

fig = plt.figure(figsize=(12, 9.6), dpi=110)
ax = fig.add_axes([0.01, 0.165, 0.98, 0.77])
face_reg = F.vreg[F.FACES_CTX[:, 0]]
pc = mc.PolyCollection(F.XY[F.FACES_CTX], facecolors='0.92', edgecolors='none', antialiased=False, zorder=0)
ax.add_collection(pc)
e = np.vstack([F.FACES_CTX[:, [0, 1]], F.FACES_CTX[:, [1, 2]], F.FACES_CTX[:, [2, 0]]])
b = e[F.vlab[e[:, 0]] != F.vlab[e[:, 1]]]
rb = F.vreg[b[:, 0]] != F.vreg[b[:, 1]]
ax.add_collection(mc.LineCollection(F.XY[b[~rb]], colors='w', linewidths=0.25, alpha=.6, zorder=1))
ax.add_collection(mc.LineCollection(F.XY[b[rb]], colors='0.45', linewidths=0.55, zorder=1))
ax.add_patch(FancyBboxPatch(SUB_BOX[:2], SUB_BOX[2], SUB_BOX[3], boxstyle='round,pad=2',
                            fc='0.97', ec='0.5', lw=0.7, ls='--', zorder=1))
if not SPL:   # spline-valued movie: no 'subcortical' caption
    ax.text(SUB_BOX[0] + SUB_BOX[2] / 2, SUB_BOX[1] - 7, 'subcortical', ha='center', va='top', fontsize=9,
            color='0.4', style='italic')
sub_marks = {}
for r, xy in F.NODE.items():
    if r in F.SUBCORT:
        sub_marks[r] = ax.plot(*xy, marker='s', ms=20, mfc='0.92', mec='0.3', mew=0.9, zorder=3)[0]
    ax.plot(*xy, marker='o', ms=4, mfc='k', mec='w', mew=0.6, zorder=6)
    ax.text(xy[0], xy[1] + 5 + (5 if r in F.SUBCORT else 0), ABBR[r], ha='center', va='bottom', fontsize=9,
            zorder=7, path_effects=[pe.withStroke(linewidth=2.5, foreground='w')])
ax.set_aspect('equal'); ax.axis('off')
ax.set_xlim(F.xmin - 8, F.xmax + 8); ax.set_ylim(-172, F.ymax + 6)

if NVF:
    fig.text(0.5, 0.965, 'New vs familiar: New \u2212 (Old + Recent)/2', ha='center', fontsize=17)
    fig.text(0.5, 0.012, 'Raw data: per subject New \u2212 (Old + Recent)/2; t across subjects. Arrows: merged spline contrast '
             '(mean of New\u2212Old and New\u2212Recent)\nsimultaneous band excludes 0, sign agrees with raw mean difference, '
             '\u22653 consecutive time points; width \u221d |t| (capped at 10).\nArrow A\u2192B: net A\u2192B GC larger for New '
             'images (or B\u2192A larger for familiar). Region colour from arrowed connections only.',
             ha='center', fontsize=8.5, color='0.3')
elif POOLED_SPLINE:
    fig.text(0.5, 0.965, 'Net Granger causality' if SPL else 'Net Granger causality, all memory stages combined (pooled spline)',
             ha='center', fontsize=17)
    fig.text(0.5, 0.012, ('Arrows: pooled spline (mean of the three stage curves) simultaneous band excludes 0, sign agrees with pooled '
                          'raw grand mean,\n\u22653 consecutive time points; direction & width from spline z = estimate/SE (capped at 6). '
                          + ('Region colour: spline z of the region\u2019s mean signed\nestimate over its arrowed connections, SE assuming '
                             'independent connections (capped at \u00b16).' if VALUES == 'spline_indep' else
                             'Region colour: mean signed spline z\nof the region\u2019s arrowed connections (capped at \u00b16).'))
             if SPL else
             'Raw data averaged over New, Recent, Old per subject; t across subjects. Arrows: pooled spline (mean of the three '
             'stage curves)\nsimultaneous band excludes 0, sign agrees with pooled raw grand mean, \u22653 consecutive time points; '
             'width \u221d pooled |t| (capped at 10).\nRegion colour from arrowed connections only.',
             ha='center', fontsize=8.5, color='0.3')
else:
    fig.text(0.5, 0.965, 'Net Granger causality, all memory stages combined', ha='center', fontsize=17)
    fig.text(0.5, 0.012, 'Raw data averaged over New, Recent, Old per subject; t across subjects. Arrows: spline simultaneous band '
             'excludes 0, sign agrees with raw\ngrand mean, ≥3 consecutive time points, in ≥1 stage; shade = number of '
             'stages; width ∝ pooled |t| (capped at 10). Region colour from arrowed connections only.\nDashed = pooled raw direction opposite to the stage-specific spline (stage-specific effect).',
             ha='center', fontsize=8.5, color='0.3')
    leg = [Line2D([0], [0], color=SHADE[n][0], alpha=SHADE[n][1], lw=2.5, label=f'significant in {n} stage' + ('s' if n > 1 else ''))
           for n in (1, 2, 3)]
    ax.legend(handles=leg, loc='lower left', fontsize=9, frameon=False)
cax = fig.add_axes([0.71, 0.1, 0.21, 0.016] if SPL else [0.68, 0.1, 0.27, 0.016])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=nnorm, cmap=ncmap), cax=cax, orientation='horizontal')
cb.set_label('\u0394 net flow t, New \u2212 familiar  (\u2190 more input | more output \u2192)' if NVF else
             ({'spline_indep': 'region spline z (independence)', 'spline': 'region mean spline z'}.get(VALUES, 'region net flow t') if SPL else 'region net flow t') + ('' if NVF else '   (← input | output →)'), fontsize=9); cb.ax.tick_params(labelsize=8)
cb.ax.xaxis.set_label_position('top')
if SPL:   # simpler scale labels: title on top, 'Inputs' / 'Outputs' at the ends
    cb.set_label('Region spline z', fontsize=10)
    cax.text(-0.02, 0.5, 'Inputs', transform=cax.transAxes, ha='right', va='center', fontsize=9)
    cax.text(1.02, 0.5, 'Outputs', transform=cax.transAxes, ha='left', va='center', fontsize=9)
tax = fig.add_axes([0.05, 0.108, 0.45, 0.012])
tax.set_xlim(times[0], times[-1]); tax.set_ylim(0, 1); tax.set_yticks([]); tax.tick_params(labelsize=8)
tax.set_facecolor('0.92')
for sp_ in tax.spines.values(): sp_.set_visible(False)
tbar = tax.barh(0.5, 0, height=1, left=times[0], color='0.3')[0]
ttxt = fig.text(0.52, 0.114, '', fontsize=14, va='center', family='monospace')
cnt = ax.text(0.01, 0.99, '', transform=ax.transAxes, va='top', fontsize=10, color='0.3')

ga = {t: x for t, x in arr.groupby('Time')}
gn = {t: x.set_index('region').t for t, x in net.groupby('Time')}
tmp = Path(tempfile.mkdtemp())
for fi, t in enumerate(times):
    nt = gn.get(t, pd.Series(dtype=float))
    rc = {r: (np.array(ncmap(nnorm(np.clip(nt[r], -NMAX, NMAX))))[:3] * 0.85 + 0.15 if r in nt.index
              else np.array([.92, .92, .92])) for r in F.REGIONS}
    fc = np.full((len(face_reg), 3), 0.92)
    for i, r in enumerate(F.REGIONS):
        fc[face_reg == i] = rc[r]
    pc.set_facecolors(fc)
    for r, mk in sub_marks.items():
        mk.set_markerfacecolor(rc[r])
    artists = []
    dd = ga.get(t, arr.iloc[:0]).sort_values(['nst', 't'], key=lambda c: c.abs() if c.name == 't' else c)
    for r in dd.itertuples():
        a, b_ = pairs[r.ROIs]
        if r.t < 0: a, b_ = b_, a
        lw = 1.0 + 3.5 * min(abs(r.t) / TMAX, 1)
        col, al = SHADE[r.nst]
        ar = FancyArrowPatch(F.NODE[a], F.NODE[b_], connectionstyle='arc3,rad=0.18',
                             arrowstyle=f'-|>,head_length={3 + lw:.1f},head_width={1.5 + lw * 0.6:.1f}',
                             lw=lw, color=col, alpha=al, shrinkA=4, shrinkB=6, zorder=4 + r.nst,
                             linestyle=(0, (2, 1.5)) if r.disagree else '-')
        ax.add_patch(ar); artists.append(ar)
    c = dd.nst.value_counts()
    cnt.set_text((f'{len(dd)} connections' if SPL else f'{len(dd)} arrows') if POOLED_SPLINE else f'{len(dd)} arrows  (1 stage: {c.get(1, 0)}, 2 stages: {c.get(2, 0)}, 3 stages: {c.get(3, 0)})')
    tbar.set_width(t - times[0]); ttxt.set_text(f't = {t:.3f}')
    fig.savefig(tmp / f'f{fi:03d}.png', dpi=110)
    for a_ in artists: a_.remove()
    print(f'frame {fi + 1}/{len(times)}', end='\r', flush=True)

subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', '4', '-i', str(tmp / 'f%03d.png'),
                '-vf', 'tpad=stop_mode=clone:stop_duration=2,pad=ceil(iw/2)*2:ceil(ih/2)*2',
                '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '18', str(out)], check=True)
shutil.copy(tmp / f'f{len(times) // 2:03d}.png', out.with_suffix('.png'))
print('\nwrote', out)
