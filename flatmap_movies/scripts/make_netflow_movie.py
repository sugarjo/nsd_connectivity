"""Condition-specific movie (panels New - Recent - Old) with regions coloured by net flow.

Net outflow of region R for one subject (stage, time):
    mean over the ROI pairs involving R of  (+gc if R is the first region, -gc if second),
    where gc is the subject's weights-weighted mean over Glasser pairs.
Then t = mean / SE across subjects. Red = net output, blue = net input.

Modes:
  raw        arrows: pair-level raw t, p < .05 uncorrected; region colour from all pairs.
  hybrid     arrows where the spline simultaneous band excludes 0; direction & width from raw t;
             region colour from arrowed pairs only; dashed = raw sign opposite to spline.
  hybrid_qc  as hybrid, plus: drop time points where spline sign != raw grand-mean sign, then keep
             only runs of >= 3 consecutive remaining time points (used for gc_hybrid_qc_netflow.mp4).

usage: python make_netflow_movie.py <data_dir> <rawstats_dir> <out.mp4> [raw|hybrid|hybrid_qc]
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

sys.path.insert(0, str(Path(__file__).parent))
import flatmap as F
data_dir, stats_dir, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
MODE = sys.argv[4] if len(sys.argv) > 4 else 'raw'      # raw | hybrid | hybrid_qc
VALUES = sys.argv[5] if len(sys.argv) > 5 else 'raw'    # raw | spline | spline_indep (display values; hybrid_qc only)
SPL = VALUES in ('spline', 'spline_indep')
SFX = '' if VALUES == 'raw' else '_' + VALUES

F.place_subcortical((185, -150), (135, -150))
SUB_BOX = (110, -168, 100, 36)
from make_movie_helpers import ABBR, split_pair, drop_short_region_runs, trim_arrow_edge_peaks, trim_region_edge_peaks  # noqa: E402

# ---------- region net-flow statistics ----------
d = pd.read_csv(data_dir / 'ROIs_all_data_used.csv', index_col=0)
d = d[d.Time <= 1 + 1e-9]
d['wg'] = d.gc_values * d.weights
s = d.groupby(['ROIs', 'Memory_Stage', 'Time', 'subjID'])[['wg', 'weights']].sum()
subj = (s.wg / s.weights).rename('gc').reset_index()
pairs = {p: split_pair(p) for p in subj.ROIs.unique()}
subj['A'] = subj.ROIs.map(lambda p: pairs[p][0])
subj['B'] = subj.ROIs.map(lambda p: pairs[p][1])
long = pd.concat([subj.assign(region=subj.A, flow=subj.gc),
                  subj.assign(region=subj.B, flow=-subj.gc)])
per_subj = long.groupby(['region', 'Memory_Stage', 'Time', 'subjID']).flow.mean()
g = per_subj.groupby(['region', 'Memory_Stage', 'Time'])
net = g.agg(mean='mean', sd='std', n='count').reset_index()
net['se'] = net.sd / np.sqrt(net.n)
net['t'] = (net['mean'] / net.se).where(net.se > 0, 0.0)
net['p'] = 2 * stats.t.sf(net.t.abs(), net.n - 1)
net.to_csv(stats_dir / 'raw_region_netflow_stats.csv', index=False)
print('subjects per region: median %d, min %d' % (net.n.median(), net.n.min()))

arr = pd.read_csv(stats_dir / 'raw_stage_stats.csv')
HYBRID = MODE in ('hybrid', 'hybrid_qc')
QC = MODE == 'hybrid_qc'
MIN_RUN = int(__import__('os').environ.get('MIN_RUN', 3))   # min consecutive significant time points per connection
if HYBRID:
    # arrow selection from the spline model, arrow size/direction from raw t
    sp = pd.read_csv(data_dir / 'ROIs_all_splines.csv', index_col=0).rename(columns={'Memory_Stage': 'panel'})
    sp['strong'] = (sp.lower_ci_simul > 0) | (sp.upper_ci_simul < 0)
    sp['sel'] = sp['strong']          # simultaneous band only (arrows and region colours)
    sp['spline_se'] = (sp.upper_ci - sp.lower_ci) / (2 * 1.959964)   # stage SE from pointwise CI
    arr = arr.merge(sp[['panel', 'ROIs', 'Time', 'predicted_gc', 'sel', 'strong', 'spline_se']],
                    on=['panel', 'ROIs', 'Time'], how='inner', validate='1:1')
    arr['disagree'] = np.sign(arr.t) != np.sign(arr.predicted_gc)
    if QC:
        # 1) drop time points where spline sign disagrees with raw grand mean
        # 2) keep only runs of >= MIN_RUN consecutive remaining significant time points
        n0 = int(arr.sel.sum())
        arr['sel'] = arr.sel & ~arr.disagree
        n1 = int(arr.sel.sum())
        step = np.diff(np.sort(arr.Time.unique())).min()
        arr = arr.sort_values(['panel', 'ROIs', 'Time']).reset_index(drop=True)
        new_run = (~arr.sel.shift(fill_value=False)) | (arr.groupby(['panel', 'ROIs']).Time.diff().fillna(step) > step * 1.5) \
            | (arr[['panel', 'ROIs']] != arr[['panel', 'ROIs']].shift()).any(axis=1)
        run_id = (new_run & arr.sel).cumsum().where(arr.sel)
        run_len = run_id.map(run_id.value_counts())
        arr['sel'] = arr.sel & (run_len >= MIN_RUN)
        # edge-peak rule: windows peaking at t=0 / t=1.0 trimmed from the edge to the first trough of |est/SE|
        T0, T1 = arr.Time.min(), arr.Time.max()
        kept = trim_arrow_edge_peaks(arr[arr.sel], ['panel', 'ROIs'], 'predicted_gc', 'spline_se', T0, T1)
        arr['sel'] = arr.set_index(['panel', 'ROIs', 'Time']).index.isin(kept.set_index(['panel', 'ROIs', 'Time']).index)
        k = arr[arr.sel]
        print(f'QC: significant {n0} -> sign-agree {n1} -> run>={MIN_RUN}: {len(k)} time points; '
              f'{k.ROIs.nunique()} connections, {k.groupby(["panel", "ROIs"]).ngroups} connection x stage')
        arr[arr.sel][['panel', 'ROIs', 'Time', 'predicted_gc', 'mean', 't', 'n']].to_csv(
            stats_dir / f'hybrid_qc{SFX}_selected_cells.csv', index=False)
    # region net flow from selected connections only (others excluded -> region grey if none)
    sel = arr.loc[arr.sel, ['panel', 'ROIs', 'Time']].rename(columns={'panel': 'Memory_Stage'})
    ls = long.merge(sel, on=['ROIs', 'Memory_Stage', 'Time'], how='inner')
    g = ls.groupby(['region', 'Memory_Stage', 'Time', 'subjID']).flow.mean().groupby(['region', 'Memory_Stage', 'Time'])
    net = g.agg(mean='mean', sd='std', n='count').reset_index()
    net['se'] = net.sd / np.sqrt(net.n)
    net['t'] = (net['mean'] / net.se).where(net.se > 0)
    net['p'] = 2 * stats.t.sf(net.t.abs(), net.n - 1)
    if SPL:
        # display values from the spline: arrows z = estimate / SE; regions from the arrowed connections' splines
        arr['t_raw'] = arr.t
        arr['t'] = arr.predicted_gc / arr.spline_se
        k_ = arr[arr.sel].copy()
        k_['A'] = k_.ROIs.map(lambda q: pairs[q][0]); k_['B'] = k_.ROIs.map(lambda q: pairs[q][1])
        lg_ = pd.concat([k_.assign(region=k_.A, fz=k_.t, fe=k_.predicted_gc), k_.assign(region=k_.B, fz=-k_.t, fe=-k_.predicted_gc)])
        lg_ = lg_.rename(columns={'panel': 'Memory_Stage'}).assign(v=lambda x: x.spline_se ** 2)
        g_ = lg_.groupby(['region', 'Memory_Stage', 'Time'])
        if VALUES == 'spline_indep':   # z of mean signed estimate, SE assuming independent connections
            net = g_.agg(m=('fe', 'mean'), vs=('v', 'sum'), n=('fe', 'count')).reset_index()
            net['t'] = net.m / (np.sqrt(net.vs) / net.n)
        else:                          # mean signed z (descriptive)
            net = g_.agg(t=('fz', 'mean'), n=('fz', 'count')).reset_index()
        net = drop_short_region_runs(net, keys=('region', 'Memory_Stage'))   # same-sign runs >= 3
    else:
        net = drop_short_region_runs(net[(net.n >= 2) & net.t.notna()], keys=('region', 'Memory_Stage'))   # same-sign runs >= 3
    if QC:
        net = trim_region_edge_peaks(net, ('region', 'Memory_Stage'), T0, T1)
    net.to_csv(stats_dir / f'hybrid{SFX}_region_netflow_stats.csv', index=False)
    print('hybrid region cells coloured: %d, subjects per region median %d' % (len(net), net.n.median()))
    s_ = arr[arr.sel]
    print('hybrid: spline-selected cells %d, raw direction disagrees in %d (%.1f%%); bold %d, bold disagree %d'
          % (len(s_), s_.disagree.sum(), 100 * s_.disagree.mean(), s_.strong.sum(), s_[s_.strong].disagree.sum()))
else:
    arr['sel'] = arr.p < .05
    arr['strong'] = True
    arr['disagree'] = False

# ---------- figure ----------
panels = ['New', 'Recent', 'Old']
TMAX, NMAX = (6.0, 6.0) if SPL else (10.0, 5.0)   # spline z runs on a narrower range than raw t
anorm = matplotlib.colors.Normalize(0, TMAX)
nnorm = matplotlib.colors.TwoSlopeNorm(0, -NMAX, NMAX)
ncmap = plt.get_cmap('RdBu_r')
times = np.sort(arr.Time.unique())

fig = plt.figure(figsize=(19.2, 6.6), dpi=100)
axes = [fig.add_axes([0.005 + i * 0.333, 0.14, 0.325, 0.76]) for i in range(3)]
face_reg = F.vreg[F.FACES_CTX[:, 0]]
reg_names = np.array(F.REGIONS)
polys, sub_marks = [], []
e = np.vstack([F.FACES_CTX[:, [0, 1]], F.FACES_CTX[:, [1, 2]], F.FACES_CTX[:, [2, 0]]])
b = e[F.vlab[e[:, 0]] != F.vlab[e[:, 1]]]
rb = F.vreg[b[:, 0]] != F.vreg[b[:, 1]]
for ax, p in zip(axes, panels):
    pc = mc.PolyCollection(F.XY[F.FACES_CTX], facecolors='0.92', edgecolors='none', antialiased=False, zorder=0)
    ax.add_collection(pc); polys.append(pc)
    ax.add_collection(mc.LineCollection(F.XY[b[~rb]], colors='w', linewidths=0.2, alpha=.6, zorder=1))
    ax.add_collection(mc.LineCollection(F.XY[b[rb]], colors='0.45', linewidths=0.45, zorder=1))
    ax.add_patch(FancyBboxPatch(SUB_BOX[:2], SUB_BOX[2], SUB_BOX[3], boxstyle='round,pad=2',
                                fc='0.97', ec='0.5', lw=0.6, ls='--', zorder=1))
    ax.text(SUB_BOX[0] + SUB_BOX[2] / 2, SUB_BOX[1] - 7, 'subcortical', ha='center', va='top',
            fontsize=7, color='0.4', style='italic')
    sm = {}
    for r, xy in F.NODE.items():
        if r in F.SUBCORT:
            sm[r] = ax.plot(*xy, marker='s', ms=14, mfc='0.92', mec='0.3', mew=0.8, zorder=3)[0]
        ax.plot(*xy, marker='o', ms=3, mfc='k', mec='w', mew=0.5, zorder=6)
        ax.text(xy[0], xy[1] + 5 + (4 if r in F.SUBCORT else 0), ABBR[r], ha='center', va='bottom',
                fontsize=6.5, zorder=7, path_effects=[pe.withStroke(linewidth=2, foreground='w')])
    sub_marks.append(sm)
    ax.set_aspect('equal'); ax.axis('off')
    ax.set_xlim(F.xmin - 8, F.xmax + 8); ax.set_ylim(-172, F.ymax + 6)
    ax.set_title(p, fontsize=15, fontweight='bold', pad=2)

fig.text(0.5, 0.955, ('Net Granger causality by memory stage — model splines (z = estimate/SE)' if SPL else
                       'Net Granger causality by memory stage — raw data, arrows selected by spline model'
                       if HYBRID else
                       'Net Granger causality by memory stage, raw data — regions coloured by net output/input'),
         ha='center', fontsize=15)
if QC:
    arrow_note = ('Arrows: spline simultaneous band excludes 0, same sign as raw grand mean, for \u22653 consecutive '
                  'time points; direction & width from ' + ('spline z = estimate/SE (capped at 6).' if SPL else 'raw pair-level t (capped at 10).'))
elif HYBRID:
    arrow_note = ('Arrows: shown where the spline simultaneous band excludes 0; direction & width from raw pair-level t '
                  '(capped at 10); dashed = raw direction opposite to spline.')
else:
    arrow_note = 'Arrows: pair-level t, p < .05 uncorrected; width \u221d |t| (capped at 10).'
fig.text(0.405, 0.035, ({'spline_indep': 'Region colour: spline z of the region’s mean signed estimate, SE assuming independent connections ',
                        'spline': 'Region colour: mean signed spline z of the region’s connections '}.get(VALUES,
                        'Region colour: t across subjects of each region’s mean signed GC over its pairs '))
         + f'(red = net output, blue = net input; capped at ±{NMAX:g}). ' + ('Only connections with an arrow are used; grey = no arrows or outside analysed regions.' if HYBRID else 'Grey = parcels outside the analysed regions.'),
         ha='center', fontsize=9, color='0.3')
fig.text(0.405, 0.012, arrow_note, ha='center', fontsize=9, color='0.3')
cax = fig.add_axes([0.80, 0.08, 0.15, 0.018])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=nnorm, cmap=ncmap), cax=cax, orientation='horizontal')
cb.set_label({'spline_indep': 'region spline z (independence)', 'spline': 'region mean spline z'}.get(VALUES, 'region net flow t') + '   (← input | output →)', fontsize=8); cb.ax.tick_params(labelsize=7)
cb.ax.xaxis.set_label_position('top')
tax = fig.add_axes([0.05, 0.09, 0.6, 0.012])
tax.set_xlim(times[0], times[-1]); tax.set_ylim(0, 1); tax.set_yticks([]); tax.tick_params(labelsize=7)
tax.set_facecolor('0.92')
for sp in tax.spines.values(): sp.set_visible(False)
tbar = tax.barh(0.5, 0, height=1, left=times[0], color='0.3')[0]
ttxt = fig.text(0.665, 0.096, '', fontsize=13, va='center', family='monospace')
cnt = [ax.text(0.01, 0.99, '', transform=ax.transAxes, va='top', fontsize=8, color='0.3') for ax in axes]

ga = {k: v for k, v in arr.groupby(['panel', 'Time'])}
gn = {k: v.set_index('region').t for k, v in net.groupby(['Memory_Stage', 'Time'])}
tmp = Path(tempfile.mkdtemp())
for fi, t in enumerate(times):
    artists = []
    for ax, p, pc, sm, ct in zip(axes, panels, polys, sub_marks, cnt):
        nt = gn.get((p, t), pd.Series(dtype=float))
        rc = {r: (np.array(ncmap(nnorm(np.clip(nt[r], -NMAX, NMAX))))[:3] * 0.85 + 0.15 if r in nt.index and np.isfinite(nt[r])
                  else np.array([.92, .92, .92])) for r in F.REGIONS}
        fc = np.full((len(face_reg), 3), 0.92)
        for i, r in enumerate(F.REGIONS):
            fc[face_reg == i] = rc[r]
        pc.set_facecolors(fc)
        for r, mk in sm.items():
            mk.set_markerfacecolor(rc[r])
        dd = ga[(p, t)]
        dd = dd[dd.sel].assign(a=lambda x: x.t.abs()).sort_values('a')
        for r in dd.itertuples():
            a, b_ = pairs[r.ROIs]
            if r.t < 0: a, b_ = b_, a
            lw = 0.8 + 3.2 * min(abs(r.t) / TMAX, 1)
            ar = FancyArrowPatch(F.NODE[a], F.NODE[b_], connectionstyle='arc3,rad=0.18',
                                 arrowstyle=f'-|>,head_length={2.5 + lw:.1f},head_width={1.2 + lw * 0.6:.1f}',
                                 lw=lw, color='0.12', alpha=0.85 if r.strong else 0.35,
                                 linestyle=(0, (2, 1.5)) if r.disagree else '-',
                                 shrinkA=4, shrinkB=5, zorder=5 if r.strong else 4)
            ax.add_patch(ar); artists.append(ar)
        if HYBRID:
            ct.set_text(f'{len(dd)} arrows' if QC else f'{len(dd)} arrows ({int(dd.disagree.sum())} dashed)')
        else:
            ct.set_text(f'{len(dd)} arrows (p<.05 uncorr.)')
    tbar.set_width(t - times[0]); ttxt.set_text(f't = {t:.3f}')
    fig.savefig(tmp / f'f{fi:03d}.png', dpi=100)
    for a_ in artists: a_.remove()
    print(f'frame {fi + 1}/{len(times)}', end='\r', flush=True)

subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', '4', '-i', str(tmp / 'f%03d.png'),
                '-vf', 'tpad=stop_mode=clone:stop_duration=2,pad=ceil(iw/2)*2:ceil(ih/2)*2',
                '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '18', str(out)], check=True)
shutil.copy(tmp / f'f{len(times) // 2:03d}.png', out.with_suffix('.png'))
print('\nwrote', out)
