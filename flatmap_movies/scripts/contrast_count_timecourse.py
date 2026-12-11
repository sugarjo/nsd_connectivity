"""Number of significant contrast connections over time, split by the condition in which each connection is stronger.

Reads contrast_dominant_<new_minus_seen|recent_minus_old>[_bonf3][_fdranova]_cells.csv (the arrows of the
dominant-condition contrast movie) and counts, per time point, the connections whose contrast is significant and
whose dominant condition (larger |spline z|) is the first condition (teal) or the second condition (orange).

usage: python contrast_count_timecourse.py <tables_dir> <out.svg|png> [new_vs_seen|recent_vs_old] [bonf3] [fdranova]
       [title=...] [labels=A,B] [ymax=N]  (ymax: shared y-axis across figures)
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

T, out = Path(sys.argv[1]), Path(sys.argv[2])
args = sys.argv[3:]
RO = 'recent_vs_old' in args
f = T / (f"contrast_dominant_{'recent_minus_old' if RO else 'new_minus_seen'}"
         + ('_bonf3' if 'bonf3' in args else '') + ('_fdranova' if 'fdranova' in args else '') + '_cells.csv')
LABELS = next((a.split('=', 1)[1].split(',') for a in args if a.startswith('labels=')),
              ['Recent', 'Old'] if RO else ['New', 'Seen before'])
TITLE = next((a.split('=', 1)[1] for a in args if a.startswith('title=')), None)
COL = {'new': '#01665e', 'seen': '#b35806'}
if RO: COL = {'new': '#b8251a', 'seen': '#d9a10a'}   # Within day red, Between days gold (as in the movies)
plt.rcParams['svg.fonttype'] = 'none'

d = pd.read_csv(f); d = d[d.sel]
times = np.sort(pd.read_csv(T / 'familiar_spline.csv', usecols=['Time']).Time.unique())
cnt = {k: d[d.dom == k].groupby('Time').ROIs.nunique().reindex(times, fill_value=0) for k in ['new', 'seen']}
ms = times * 1000

fig, ax = plt.subplots(figsize=(7.5, 3.6), dpi=200)
for k, lab in zip(['new', 'seen'], LABELS):
    n_conn = d[d.dom == k].ROIs.nunique()
    ax.plot(ms, cnt[k].values, color=COL[k], lw=2.2, marker='o', ms=3.5, label=f'Stronger for {lab}')
    pk = cnt[k].idxmax()
    ax.annotate(f'{cnt[k].max()} at {pk * 1000:.0f} ms', (pk * 1000, cnt[k].max()), xytext=(0, 7),
                textcoords='offset points', ha='center', fontsize=8, color=COL[k], bbox=dict(fc='white', ec='none', pad=0.5, alpha=0.85))
tot = cnt['new'] + cnt['seen']
ax.plot(ms, tot.values, color='0.6', lw=1.2, ls='--', label='Total')
YMAX = next((float(a.split('=', 1)[1]) for a in args if a.startswith('ymax=')), max(tot.max(), 1) * 1.15)
ax.set_xlim(0, 1000); ax.set_ylim(0, YMAX)
ax.set_xlabel('Time after image onset (ms)'); ax.set_ylabel('Significant connections')
ax.yaxis.get_major_locator().set_params(integer=True)
for s in ['top', 'right']: ax.spines[s].set_visible(False)
ax.legend(frameon=False, fontsize=8, loc='upper left', bbox_to_anchor=(0.0, 1.02))
ax.set_title(TITLE or f'{LABELS[0]} vs {LABELS[1]}: significant contrast connections', fontsize=10, loc='left')
fig.text(0.01, 0.01, 'Connection assigned to the condition with the larger |spline z| at each time point '
         f'({d.ROIs.nunique()} connections in total).', fontsize=6.5, color='0.4')
fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig(out)
pd.DataFrame({'time_ms': ms.round(1), f'n_{LABELS[0]}': cnt['new'].values, f'n_{LABELS[1]}': cnt['seen'].values,
              'n_total': tot.values}).to_csv(out.with_suffix('.csv'), index=False)
print(f, 'peaks:', {k: (int(cnt[k].max()), round(cnt[k].idxmax() * 1000)) for k in cnt})
