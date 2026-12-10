"""Time course of |seen before| − |New| (raw data), mean ± SEM across patients, per band.

Per patient, connection and time point: net GC = weighted mean over Glasser pairs; seen before = (Old + Recent)/2;
diff = |seen before| − |New|; averaged over the patient's connections. Row 1: all connections; row 2: only the band's
significant New vs seen before connections (if '::<cells.csv>' given). One-sample t-test across patients per time
point, BH-FDR across time points (filled squares q < .05, open squares p < .05 uncorrected).

usage: python abs_diff_timecourse.py <out.svg> Delta=<data_dir>[::<cells.csv>] Theta=... Alpha=...
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['svg.fonttype'] = 'none'
NEW, SEEN = '#01665e', '#b35806'


def bh(p):
    p = np.asarray(p); n = len(p); o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    r = np.empty(n); r[o] = np.minimum(q, 1); return r


out = Path(sys.argv[1]); bands = []
for a in sys.argv[2:]:
    b, D = a.split('=', 1); f = None
    if '::' in D: D, f = D.split('::')
    bands.append((b, D, f))
nrow = 2 if any(f for _, _, f in bands) else 1
fig, axs = plt.subplots(nrow, len(bands), figsize=(4.4 * len(bands), 2.9 * nrow + 0.4), dpi=200, sharex=True, squeeze=False)
rows = []
for j, (b, D, f) in enumerate(bands):
    d = pd.read_csv(Path(D) / 'ROIs_all_data_used.csv', usecols=['subjID', 'Time', 'Memory_Stage', 'ROIs', 'gc_values', 'weights'])
    d = d[d.Time <= 1 + 1e-9]; d['wg'] = d.gc_values * d.weights
    s = d.groupby(['subjID', 'ROIs', 'Time', 'Memory_Stage'])[['wg', 'weights']].sum()
    w = (s.wg / s.weights).unstack('Memory_Stage')
    diff = (((w['Old'] + w['Recent']) / 2).abs() - w['New'].abs()).dropna().rename('diff').reset_index()
    sets = [('All connections', None)] + ([('Significant contrast connections', set(pd.read_csv(f).ROIs))] if f else [])
    for i, (lab, keep) in enumerate(sets):
        x = diff if keep is None else diff[diff.ROIs.isin(keep)]
        subj = x.groupby(['subjID', 'Time'])['diff'].mean().unstack('Time')
        times = subj.columns.values; ms = times * 1000
        m, se = subj.mean().values, subj.sem().values
        p = np.array([stats.ttest_1samp(subj[t].dropna(), 0).pvalue for t in times]); q = bh(p)
        ax = axs[i, j]
        ax.axhline(0, color='0.5', lw=0.6)
        ax.fill_between(ms, m - se, m + se, color='0.6', alpha=0.3, lw=0)
        ax.plot(ms, m, color='0.15', lw=2)
        lo, hi = np.nanmin(m - se), np.nanmax(m + se); r = hi - lo; y = lo - 0.08 * r
        sig = q < .05; unc = (p < .05) & ~sig
        ax.scatter(ms[sig], np.full(sig.sum(), y), marker='s', s=12, color=[SEEN if v > 0 else NEW for v in m[sig]])
        ax.scatter(ms[unc], np.full(unc.sum(), y), marker='s', s=12, facecolors='none',
                   edgecolors=[SEEN if v > 0 else NEW for v in m[unc]], lw=0.8)
        ax.set_ylim(lo - 0.16 * r, hi + 0.08 * r); ax.set_xlim(0, 1000)
        ax.text(-0.005, 1.0, '↑ seen before stronger', transform=ax.transAxes, ha='left', va='bottom', fontsize=6.5, color=SEEN)
        ax.text(0.33, 1.0, '↓ New stronger', transform=ax.transAxes, ha='left', va='bottom', fontsize=6.5, color=NEW)
        n_c = x.ROIs.nunique(); n_s = subj.shape[0]
        ax.set_title(f'{b} — {lab.lower()} ({n_c}, n = {n_s})', fontsize=8.5, loc='left', pad=12)
        if j == 0: ax.set_ylabel('|seen before| − |New|\n(mean net GC)')
        if i == nrow - 1: ax.set_xlabel('Time after image onset (ms)')
        if False: ax.set_xlabel('Time after image onset (ms)')
        for sp in ['top', 'right']: ax.spines[sp].set_visible(False)
        for t, mm, ss, pp, qq in zip(ms, m, se, p, q):
            rows.append(dict(band=b, set=lab, time_ms=round(t, 1), diff=mm, sem=ss, p=pp, q_fdr=qq))
        print(b, lab, 'p<.05:', [round(t) for t in ms[p < .05]], 'FDR:', [round(t) for t in ms[sig]])
fig.text(0.01, 0.005, 'Per patient: |net GC| per connection (weighted mean over Glasser pairs; seen before = (Old + Recent)/2), '
         '|seen before| − |New| averaged over the patient\'s connections; mean ± SEM across patients. Squares: one-sample t-test across patients, '
         'filled = BH-FDR q < .05 across time points, open = p < .05 uncorrected (colour = stronger condition).'
         + (' Bottom row: only each band\'s significant New vs seen before connections (p × 3 + FDR anova); selected for a difference, so not independent evidence.' if nrow == 2 else ''),
         fontsize=6.2, color='0.4', wrap=True)
fig.tight_layout(rect=(0, 0.05, 1, 1)); fig.savefig(out); fig.savefig(out.with_suffix('.png'))
pd.DataFrame(rows).to_csv(out.with_suffix('.csv'), index=False)
