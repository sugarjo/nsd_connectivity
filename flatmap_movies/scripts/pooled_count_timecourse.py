"""Number of significant connections over time in the pooled (all conditions) spline movies, one line per band.

Reads pooled_spline_spline_indep_selected_cells.csv (the arrows of gc_pooled_spline_netflow_spline_indep.mp4) for each
band and counts, per time point, the connections whose pooled net GC differs significantly from 0.

usage: python pooled_count_timecourse.py <out.svg|png> Delta=<tables> Theta=<tables> Alpha=<tables> [title=...]
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = Path(sys.argv[1])
bands = [a.split('=', 1) for a in sys.argv[2:] if '=' in a and not a.startswith('title=')]
TITLE = next((a.split('=', 1)[1] for a in sys.argv[2:] if a.startswith('title=')), 'Significant connections over time (all conditions)')
COL = {'Delta': '#3b5ba5', 'Theta': '#c8553d', 'Alpha': '#4d9a6a'}
plt.rcParams['svg.fonttype'] = 'none'

times = np.sort(pd.read_csv(Path(bands[0][1]) / 'pooled_spline.csv', usecols=['Time']).Time.unique())
ms = times * 1000
fig, ax = plt.subplots(figsize=(7.5, 3.6), dpi=200)
res = {'time_ms': ms.round(1)}
used = []   # (peak ms, count, colour) per band; labels placed after the loop
for b, T in bands:
    d = pd.read_csv(Path(T) / 'pooled_spline_spline_indep_selected_cells.csv')
    c = d.groupby('Time').ROIs.nunique().reindex(times, fill_value=0)
    res[f'n_{b}'] = c.values
    ax.plot(ms, c.values, color=COL.get(b), lw=2.2, marker='o', ms=3.5, label=f'{b} ({d.ROIs.nunique()} connections)')
    pk = c.idxmax()
    used.append((pk * 1000, int(c.max()), COL.get(b)))
    print(b, 'peak', int(c.max()), 'at', round(pk * 1000), 'ms; total', d.ROIs.nunique())
placed = []   # label y positions (data units), stacked so labels at nearby peaks do not overlap
for t_, n_, col in sorted(used, key=lambda u: -u[1]):
    y = n_ + 1.0
    for tp, yp in placed:
        if abs(tp - t_) < 150 and y > yp - 1.8:
            y = yp + 1.8
    placed.append((t_, y))
    ax.text(t_, y, f'{n_} at {t_:.0f} ms', ha='center', va='bottom', fontsize=8, color=col,
            bbox=dict(fc='white', ec='none', pad=0.5, alpha=0.85))
ax.set_xlim(0, 1000); ax.set_ylim(0, max(max(v) for k, v in res.items() if k != 'time_ms') * 1.25)
ax.set_xlabel('Time after image onset (ms)'); ax.set_ylabel('Significant connections')
ax.yaxis.get_major_locator().set_params(integer=True)
for s in ['top', 'right']: ax.spines[s].set_visible(False)
ax.legend(frameon=False, fontsize=8, loc='upper right')
ax.set_title(TITLE, fontsize=10, loc='left')
fig.text(0.01, 0.01, 'Connections whose net GC, pooled over New, Recent and Old, differs from 0 (simultaneous band; '
         'same inclusion rules as the pooled movies).', fontsize=6.5, color='0.4')
fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig(out)
pd.DataFrame(res).to_csv(out.with_suffix('.csv'), index=False)
