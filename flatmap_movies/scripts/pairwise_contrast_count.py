"""Pairwise condition contrasts (New - Old, New - Recent, Old - Recent): significant connections over time, each assigned
to the condition in which the connection is stronger, one panel per band.

Per contrast, connection and time point (ROIs_all_full_contrast_set.csv), the same rules as the contrast movies:
  - Bonferroni x3 across contrasts: |Estimate/SE| > c1, with c1 from the simultaneous critical value (Crit_Val_Used)
    via the effective number of time points (as in three_panel_movie.py, bonf3);
  - connection gate FDR_anova.p < .05;
  - the sign agrees with the raw mean difference across patients;
  - >= MIN_RUN consecutive time points (Delta 4, Theta 2, Alpha 1; env MIN_RUN_<band>);
  - edge rule (EDGE_ON=est): windows peaking at t = 0 / t = 1.0 trimmed from that edge to the first trough.
Each significant cell is assigned to the condition (of the two compared) with the larger |stage spline z|.
Count per condition and time point = number of connections assigned to that condition in at least one contrast.

usage: python pairwise_contrast_count.py <out.svg|png> Delta=<data_dir> Theta=<data_dir> Alpha=<data_dir>
"""
import sys, os
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import norm
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from make_movie_helpers import trim_edge_peaks

out = Path(sys.argv[1])
bands = [a.split('=', 1) for a in sys.argv[2:] if '=' in a]
MINRUN = {'Delta': 4, 'Theta': 2, 'Alpha': 1}
CONTRASTS = [('New - Old', 'New', 'Old'), ('New - Recent', 'New', 'Recent'), ('Old - Recent', 'Old', 'Recent')]
STAGES = ['New', 'Recent', 'Old']
COL = {'New': '#01665e', 'Recent': '#b8251a', 'Old': '#d9a10a'}
LAB = {'New': 'New', 'Recent': 'Recent (within day)', 'Old': 'Old (between days)'}
Z, BONF = 1.959964, 3
EDGE_EST = os.environ.get('EDGE_ON', 'est') == 'est'
plt.rcParams['svg.fonttype'] = 'none'


def cells(D, min_run):
    d = pd.read_csv(D / 'ROIs_all_data_used.csv', index_col=0)
    d = d[d.Time <= 1 + 1e-9]
    d['wg'] = d.gc_values * d.weights
    s = d.groupby(['ROIs', 'Memory_Stage', 'Time', 'subjID'])[['wg', 'weights']].sum()
    w = (s.wg / s.weights).unstack('Memory_Stage')
    sp = pd.read_csv(D / 'ROIs_all_splines.csv', index_col=0)
    sz = (sp.predicted_gc / ((sp.upper_ci - sp.lower_ci) / (2 * Z))).set_axis(
        pd.MultiIndex.from_frame(sp[['Memory_Stage', 'ROIs', 'Time']]))
    c = pd.read_csv(D / 'ROIs_all_full_contrast_set.csv', index_col=0)
    c = c[c.Time <= 1 + 1e-9]
    ok = set(c.groupby('ROIs')['FDR_anova.p'].first().loc[lambda x: x < 0.05].index)
    res = []
    for name, A, B in CONTRASTS:
        x = c[(c.Contrast == name) & c.ROIs.isin(ok)].copy()
        raw = (w[A] - w[B]).groupby(['ROIs', 'Time']).agg(['mean', 'std', 'count'])
        x = x.merge(raw.reset_index(), on=['ROIs', 'Time'], how='inner')
        crit0 = x.Crit_Val_Used
        neff = np.log(0.95) / np.log1p(-2 * norm.sf(crit0))
        crit1 = norm.isf((1 - (1 - 0.05 / BONF) ** (1 / neff)) / 2)
        x['z'] = x.Estimate / x.SE
        x['sel'] = (x.z.abs() > crit1) & (np.sign(x['mean']) == np.sign(x.Estimate))
        x = x.sort_values(['ROIs', 'Time']).reset_index(drop=True)
        step = np.diff(np.sort(x.Time.unique())).min()
        new_run = (~x.sel.shift(fill_value=False)) | (x.ROIs != x.ROIs.shift()) | (x.Time.diff() > step * 1.5)
        rid = (new_run & x.sel).cumsum().where(x.sel)
        x['sel'] = x.sel & (rid.map(rid.value_counts()) >= min_run)
        x['window'] = rid.where(x.sel)
        k = x[x.sel].assign(zz=lambda q: (q.Estimate if EDGE_EST else q.z).abs())
        keep, _ = trim_edge_peaks(k, 'window', 'zz', x.Time.min(), x.Time.max(), min_run)
        k = k[keep].copy()
        zA = np.array([sz.get((A, r, t), np.nan) for r, t in zip(k.ROIs, k.Time)])
        zB = np.array([sz.get((B, r, t), np.nan) for r, t in zip(k.ROIs, k.Time)])
        k['contrast'] = name
        k['dom'] = np.where(np.abs(zA) >= np.abs(zB), A, B)
        k['dom_z'] = np.where(k.dom == A, zA, zB)
        res.append(k[['contrast', 'ROIs', 'Time', 'Estimate', 'SE', 'z', 'dom', 'dom_z']])
    return pd.concat(res), np.sort(c.Time.unique())


fig, axes = plt.subplots(2, len(bands), figsize=(4.2 * len(bands), 6.4), dpi=200, sharey='row')
axes = np.atleast_2d(axes)
tabs, summ = [], []
for j, (b, D) in enumerate(bands):
    k, times = cells(Path(D), int(os.environ.get(f'MIN_RUN_{b}', MINRUN.get(b, 3))))
    k.assign(band=b).to_csv(out.with_name(f'pairwise_contrast_cells_{b.lower()}.csv'), index=False)
    ms = times * 1000
    ax = axes[0, j]
    for st in STAGES:
        x = k[k.dom == st]
        n = x.groupby('Time').ROIs.nunique().reindex(times, fill_value=0)
        ax.plot(ms, n.values, color=COL[st], lw=1.8, marker='o', ms=2.5, label=f'{LAB[st]} ({x.ROIs.nunique()})')
        tabs.append(pd.DataFrame({'band': b, 'series': f'stronger for {st}', 'time_ms': ms.round(1), 'n': n.values}))
        summ.append(f'{b:6s} stronger for {st:7s}: {x.ROIs.nunique():3d} connections, peak {n.max()} at {n.idxmax() * 1000:.0f} ms')
    tot = k.groupby('Time').ROIs.nunique().reindex(times, fill_value=0)
    ax.plot(ms, tot.values, color='0.6', lw=1.1, ls='--', label=f'Any contrast ({k.ROIs.nunique()})')
    tabs.append(pd.DataFrame({'band': b, 'series': 'any contrast', 'time_ms': ms.round(1), 'n': tot.values}))
    summ.append(f'{b:6s} any contrast: {k.ROIs.nunique()} connections, peak {tot.max()} at {tot.idxmax() * 1000:.0f} ms')
    ax.set_title(f'{b}: assigned to the stronger condition', fontsize=9, loc='left')
    ax.legend(frameon=False, fontsize=6.5, loc='upper right', title='connections in total', title_fontsize=6)
    ax2 = axes[1, j]
    for (name, A, B), ls in zip(CONTRASTS, ['-', '--', ':']):
        x = k[k.contrast == name]
        n = x.groupby('Time').ROIs.nunique().reindex(times, fill_value=0)
        ax2.plot(ms, n.values, color='0.25', lw=1.6, ls=ls, label=f'{name.replace("-", "vs")} ({x.ROIs.nunique()})')
        tabs.append(pd.DataFrame({'band': b, 'series': name, 'time_ms': ms.round(1), 'n': n.values}))
        summ.append(f'{b:6s} {name}: {x.ROIs.nunique()} connections, peak {n.max()} at {n.idxmax() * 1000:.0f} ms')
    ax2.set_title(f'{b}: per contrast', fontsize=9, loc='left')
    ax2.legend(frameon=False, fontsize=6.5, loc='upper right', title='connections in total', title_fontsize=6)
    ax2.set_xlabel('Time after image onset (ms)')
    for a_ in (ax, ax2):
        a_.set_xlim(0, 1000)
        for s in ['top', 'right']: a_.spines[s].set_visible(False)
for i in range(2):
    axes[i, 0].set_ylabel('Significant connections')
    axes[i, 0].yaxis.get_major_locator().set_params(integer=True)
    axes[i, 0].set_ylim(0, max(t.n.max() for t in tabs) * 1.45)
fig.suptitle('Pairwise condition contrasts: significant connections over time', fontsize=11, x=0.01, ha='left')
fig.text(0.01, 0.008, 'New vs Old, New vs Recent, Old vs Recent; p × 3 (Bonferroni across contrasts) + FDR anova, sign agrees '
         'with the raw mean difference, minimum run Delta 4 / Theta 2 / Alpha 1, edge rule.\nTop: each significant cell '
         'assigned to the compared condition with the larger |spline z|; a connection counts for a condition if it wins in '
         'at least one contrast.', fontsize=6.3, color='0.4')
fig.tight_layout(rect=(0, 0.04, 1, 0.96))
fig.savefig(out)
pd.concat(tabs).pivot_table(index='time_ms', columns=['band', 'series'], values='n').to_csv(out.with_suffix('.csv'))
print('\n'.join(summ))
