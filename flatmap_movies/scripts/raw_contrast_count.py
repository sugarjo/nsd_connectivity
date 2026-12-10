"""Raw-data analogue of the contrast count plot: per time point, number of connections whose subject-level difference
New − seen before (seen before = (Old + Recent)/2) is significant in a paired t-test across patients (p < .05,
uncorrected; connections with >= 3 patients), split by the condition with the larger |mean net GC| across patients.
Dashed line: number expected by chance (5% of tested connections).

usage: python raw_contrast_count.py <out.svg|png> Delta=<data_dir> Theta=<data_dir> Alpha=<data_dir>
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
COL = {'new': '#01665e', 'seen': '#b35806'}
plt.rcParams['svg.fonttype'] = 'none'
fig, axs = plt.subplots(1, len(bands), figsize=(4.6 * len(bands), 3.6), dpi=200, squeeze=False, sharey=True)
rows = []
for j, (b, D) in enumerate(bands):
    d = pd.read_csv(Path(D) / 'ROIs_all_data_used.csv', usecols=['subjID', 'Time', 'Memory_Stage', 'ROIs', 'gc_values', 'weights'])
    d = d[d.Time <= 1 + 1e-9]
    if b in PAIRS:
        d = d[d.ROIs.isin(set(pd.read_csv(PAIRS[b]).ROIs))]
    d['wg'] = d.gc_values * d.weights
    s = d.groupby(['subjID', 'ROIs', 'Time', 'Memory_Stage'])[['wg', 'weights']].sum()
    w = (s.wg / s.weights).unstack('Memory_Stage')
    x = pd.DataFrame({'new': w['New'], 'seen': (w['Old'] + w['Recent']) / 2}).dropna().reset_index()
    x['diff'] = x.new - x.seen
    g = x.groupby(['ROIs', 'Time'])
    r = g.agg(n=('diff', 'size'), mn=('new', 'mean'), ms=('seen', 'mean')).reset_index()
    r['p'] = g['diff'].apply(lambda v: stats.ttest_1samp(v, 0).pvalue if len(v) >= 3 else np.nan).values
    r = r[r.n >= 3]
    r['dom'] = np.where(r.mn.abs() >= r.ms.abs(), 'new', 'seen')
    sig = r[r.p < 0.05]
    times = np.sort(r.Time.unique()); ms = times * 1000
    cnt = {k: sig[sig.dom == k].groupby('Time').size().reindex(times, fill_value=0) for k in COL}
    chance = 0.05 * r.groupby('Time').size().reindex(times)
    ax = axs[0, j]
    for k, lab in [('new', 'Stronger for New'), ('seen', 'Stronger for seen before')]:
        ax.plot(ms, cnt[k].values, color=COL[k], lw=2, marker='o', ms=3, label=lab)
    ax.plot(ms, (cnt['new'] + cnt['seen']).values, color='0.6', lw=1.2, ls='--', label='Total')
    ax.plot(ms, chance.values, color='0.3', lw=1, ls=':', label='Expected by chance (5%)')
    ax.set_ylim(0, max(chance.max(), (cnt['new'] + cnt['seen']).max()) * 1.6)
    ax.set_title(f'{b}  ({r.ROIs.nunique()} connections tested)', fontsize=9, loc='left')
    ax.set_xlim(0, 1000); ax.set_xlabel('Time after image onset (ms)')
    for sp in ['top', 'right']: ax.spines[sp].set_visible(False)
    if j == 0: ax.set_ylabel('Connections with p < .05'); ax.legend(frameon=False, fontsize=7, loc='upper left', ncol=2)
    for t, a_, b_, c_ in zip(ms, cnt['new'].values, cnt['seen'].values, chance.values):
        rows.append(dict(band=b, time_ms=round(t, 1), n_new=a_, n_seen=b_, n_total=a_ + b_, expected_chance=c_))
    tot = cnt['new'] + cnt['seen']
    print(b, 'tested', r.ROIs.nunique(), '| total sig per time: mean', round(tot.mean(), 1), 'max', tot.max(), 'at', round(tot.idxmax() * 1000),
          '| chance', round(chance.mean(), 1), '| time points above chance', int((tot > chance).sum()), 'of', len(times))
fig.text(0.01, 0.01, 'Raw subject-level net GC (weighted mean over Glasser pairs); paired t-test New vs (Old + Recent)/2 across patients, '
         'p < .05 uncorrected, per connection and time point; no spline, no multiple-comparison correction, no run-length rule.' + ('\nOnly the connections with a significant New vs seen before spline contrast (p × 3 + FDR anova) in each band.' if PAIRS else ''),
         fontsize=6.3, color='0.4')
fig.tight_layout(rect=(0, 0.08 if PAIRS else 0.05, 1, 1))
fig.savefig(out)
pd.DataFrame(rows).to_csv(out.with_suffix('.csv'), index=False)
