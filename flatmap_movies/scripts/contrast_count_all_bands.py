"""Three-panel version of the contrast count plot (one panel per band, shared y-axis), from the per-band CSVs written by
contrast_count_timecourse.py.

usage: python contrast_count_all_bands.py <out.svg|png> Delta=<count.csv> Theta=<count.csv> Alpha=<count.csv> [title=...]
"""
import sys
from pathlib import Path
import pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = Path(sys.argv[1])
bands = [a.split('=', 1) for a in sys.argv[2:] if '=' in a and not a.startswith('title=')]
TITLE = next((a.split('=', 1)[1] for a in sys.argv[2:] if a.startswith('title=')), None)
PAL = {'New': '#01665e', 'Seen before': '#b35806', 'Within day': '#b8251a', 'Between days': '#d9a10a'}
_cols = [c[2:] for c in pd.read_csv(bands[0][1], nrows=0).columns if c.startswith('n_') and c != 'n_total']
COL = {k: PAL.get(k, c) for k, c in zip(_cols, ['#01665e', '#b35806'])}
plt.rcParams['svg.fonttype'] = 'none'
ds = {b: pd.read_csv(f) for b, f in bands}
ymax = max(d.n_total.max() for d in ds.values()) * 1.3
fig, axs = plt.subplots(1, len(bands), figsize=(4.4 * len(bands), 3.5), dpi=200, sharey=True, squeeze=False)
for ax, (b, d) in zip(axs[0], ds.items()):
    placed = []
    for k in COL:
        c = d[f'n_{k}']
        ax.plot(d.time_ms, c, color=COL[k], lw=2, marker='o', ms=3, label=f'Stronger for {k}')
        i = c.idxmax()
        dy = 6 + 11 * sum(abs(d.time_ms[i] - x) < 120 and c.max() == y for x, y in placed)   # stack labels that would overlap
        placed.append((d.time_ms[i], c.max()))
        ax.annotate(f'{c.max()} at {d.time_ms[i]:.0f} ms', (d.time_ms[i], c.max()), xytext=(0, dy), textcoords='offset points',
                    ha='center', fontsize=7.5, color=COL[k], bbox=dict(fc='white', ec='none', pad=0.4, alpha=0.85))
    ax.plot(d.time_ms, d.n_total, color='0.6', lw=1.1, ls='--', label='Total')
    ax.set_title(b, fontsize=11, loc='left')
    ax.set_xlim(0, 1000); ax.set_ylim(0, ymax); ax.set_xlabel('Time after image onset (ms)')
    ax.yaxis.get_major_locator().set_params(integer=True)
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
axs[0, 0].set_ylabel('Significant connections')
axs[0, 0].legend(frameon=False, fontsize=7.5, loc='upper left')
if TITLE: fig.suptitle(TITLE, fontsize=11, x=0.01, ha='left')
fig.text(0.01, 0.01, f'{_cols[0]} vs {_cols[1].lower()} spline contrast, p × 3 + FDR anova; minimum run Delta 4, Theta 2, Alpha 1 time points. '
         'Each connection assigned to the condition with the larger |spline z| at each time point.', fontsize=6.5, color='0.4')
fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig(out)
