"""Brain-wide absolute connectivity over time for New and seen-before images, from the subject-level raw data.

For every patient, connection (ROI pair) and time point: net GC per stage = weighted mean over the connection's Glasser
pairs (weights column, as in the movies); seen before = (Old + Recent)/2 (similar trial count to New); take |net GC|.
Brain-wide value per patient = mean |net GC| over that patient's connections. Top row: mean ± SEM across patients for
New and seen before. Bottom row: per-patient difference |New| − |seen before| (mean ± SEM), paired t-test across
patients at each time point, BH-FDR across time points; significant time points marked.

usage: python brainwide_abs_connectivity.py <out.svg|png> Delta=<data_dir> Theta=<data_dir> Alpha=<data_dir>
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = Path(sys.argv[1])
bands = [a.split('=', 1) for a in sys.argv[2:] if '=' in a]
# optional: Band=<data_dir>::<csv with a ROIs column> restricts the analysis to those connections
PAIRS = {b: D.split('::')[1] for b, D in bands if '::' in D}
bands = [(b, D.split('::')[0]) for b, D in bands]
COL = {'New': '#01665e', 'Seen before': '#b35806'}
plt.rcParams['svg.fonttype'] = 'none'


def bh(p):
    p = np.asarray(p); n = len(p); o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    r = np.empty(n); r[o] = np.minimum(q, 1); return r


fig, axs = plt.subplots(2, len(bands), figsize=(4.6 * len(bands), 6.4), dpi=200, sharex=True,
                        gridspec_kw=dict(height_ratios=[1.3, 1]), squeeze=False)
rows = []
for j, (b, D) in enumerate(bands):
    d = pd.read_csv(Path(D) / 'ROIs_all_data_used.csv', usecols=['subjID', 'Time', 'Memory_Stage', 'ROIs', 'gc_values', 'weights'])
    d = d[d.Time <= 1 + 1e-9]
    if b in PAIRS:
        d = d[d.ROIs.isin(set(pd.read_csv(PAIRS[b]).ROIs))]
    d['wg'] = d.gc_values * d.weights
    s = d.groupby(['subjID', 'ROIs', 'Time', 'Memory_Stage'])[['wg', 'weights']].sum()
    w = (s.wg / s.weights).unstack('Memory_Stage')
    a = pd.DataFrame({'New': w['New'].abs(), 'Seen before': ((w['Old'] + w['Recent']) / 2).abs()}).dropna()
    subj = a.groupby(['subjID', 'Time']).mean()                      # brain-wide mean |net GC| per patient
    subj['diff'] = subj['New'] - subj['Seen before']
    times = np.sort(subj.index.get_level_values('Time').unique()); ms = times * 1000
    n_s = subj.index.get_level_values('subjID').nunique()
    ax = axs[0, j]
    for k in ['New', 'Seen before']:
        m = subj[k].groupby('Time').mean().reindex(times); se = subj[k].groupby('Time').sem().reindex(times)
        ax.plot(ms, m, color=COL[k], lw=2, label=k); ax.fill_between(ms, m - se, m + se, color=COL[k], alpha=0.2, lw=0)
    ax.set_title(f'{b}  ({a.reset_index().ROIs.nunique()} connections, n = {n_s} patients)',
                 fontsize=9, loc='left')
    if j == 0: ax.set_ylabel('Brain-wide mean |net GC|'); ax.legend(frameon=False, fontsize=8)
    ax2 = axs[1, j]
    g = subj['diff'].groupby('Time')
    m, se = g.mean().reindex(times), g.sem().reindex(times)
    p = np.array([stats.ttest_1samp(subj['diff'].xs(t, level='Time'), 0).pvalue for t in times]); q = bh(p)
    ax2.plot(ms, m, color='0.2', lw=2); ax2.fill_between(ms, m - se, m + se, color='0.5', alpha=0.25, lw=0)
    ax2.axhline(0, color='0.5', lw=0.6)
    lo = (m - se).min(); hi = (m + se).max(); rng = hi - lo
    sig = q < 0.05
    ax2.scatter(ms[sig], np.full(sig.sum(), lo - 0.08 * rng), marker='s', s=10, color=[COL['New'] if x > 0 else COL['Seen before'] for x in m[sig]])
    unc = (p < 0.05) & ~sig
    ax2.scatter(ms[unc], np.full(unc.sum(), lo - 0.08 * rng), marker='s', s=10, facecolors='none', edgecolors='0.5', lw=0.6)
    ax2.set_ylim(lo - 0.15 * rng, hi + 0.1 * rng)
    ax2.set_xlabel('Time after image onset (ms)')
    if j == 0: ax2.set_ylabel('|New| − |seen before|')
    for x in (ax, ax2):
        x.set_xlim(0, 1000)
        for sp in ['top', 'right']: x.spines[sp].set_visible(False)
    for t, mm, pp, qq in zip(ms, m, p, q):
        rows.append(dict(band=b, time_ms=round(t, 1), new=subj['New'].xs(times[list(ms).index(t)], level='Time').mean(),
                         seen=subj['Seen before'].xs(times[list(ms).index(t)], level='Time').mean(), diff=mm, p=pp, q_fdr=qq))
    print(b, 'FDR-significant time points:', [round(t) for t in ms[sig]], '| p<.05 uncorrected:', [round(t) for t in ms[p < 0.05]])
fig.text(0.01, 0.005, 'Per patient: |net GC| per connection (weighted mean over Glasser pairs; seen before = (Old + Recent)/2), averaged over '
         'all of that patient\'s connections; mean ± SEM across patients. Bottom: paired difference; filled squares = BH-FDR q < .05 '
         'across time points (colour = condition with larger value), open squares = p < .05 uncorrected.' + ('\nOnly the connections with a significant New vs seen before spline contrast (p × 3 + FDR anova) in each band.' if PAIRS else ''), fontsize=6.3, color='0.4', wrap=True)
fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig(out)
pd.DataFrame(rows).to_csv(out.with_suffix('.csv'), index=False)
