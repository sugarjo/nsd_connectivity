"""Number of significant connections over time for each memory stage (New, Recent, Old), one panel per band.

Per stage and connection (ROIs_all_splines.csv): the stage spline's simultaneous band excludes 0, the sign agrees with
the raw stage mean across subjects (weights-weighted mean over Glasser pairs per subject), >= MIN_RUN consecutive time
points (env MIN_RUN_<band>, default Delta 4, Theta 2, Alpha 1, as in the contrast figures), and windows peaking at
t = 0 / t = 1.0 are trimmed from that edge to the first trough (EDGE_ON=est: |estimate|). Same rules as the pooled
(general connectivity) figures; no correction across connections.

usage: python stage_count_timecourse.py <out.svg|png> Delta=<data_dir> Theta=<data_dir> Alpha=<data_dir> [title=...]
"""
import sys, os
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from make_movie_helpers import trim_arrow_edge_peaks

out = Path(sys.argv[1])
bands = [a.split('=', 1) for a in sys.argv[2:] if '=' in a and not a.startswith('title=')]
TITLE = next((a.split('=', 1)[1] for a in sys.argv[2:] if a.startswith('title=')),
             'Significant connections over time per condition')
MINRUN = {'Delta': 4, 'Theta': 2, 'Alpha': 1}
STAGES = ['New', 'Recent', 'Old']
COL = {'New': '#01665e', 'Recent': '#b8251a', 'Old': '#d9a10a'}
LAB = {'New': 'New', 'Recent': 'Recent (within day)', 'Old': 'Old (between days)'}
plt.rcParams['svg.fonttype'] = 'none'
os.environ.setdefault('EDGE_ON', 'est')


def select(data_dir, min_run):
    d = pd.read_csv(data_dir / 'ROIs_all_data_used.csv', index_col=0)
    d = d[d.Time <= 1 + 1e-9]
    d['wg'] = d.gc_values * d.weights
    s = d.groupby(['ROIs', 'Memory_Stage', 'Time', 'subjID'])[['wg', 'weights']].sum()
    raw = (s.wg / s.weights).groupby(['ROIs', 'Memory_Stage', 'Time']).mean().rename('raw').reset_index()
    sp = pd.read_csv(data_dir / 'ROIs_all_splines.csv', index_col=0)
    sp = sp[sp.Time <= 1 + 1e-9]
    sp['se'] = (sp.upper_ci - sp.lower_ci) / (2 * 1.959964)
    a = sp.merge(raw, on=['ROIs', 'Memory_Stage', 'Time'], how='inner', validate='1:1')
    a['sel'] = ((a.lower_ci_simul > 0) | (a.upper_ci_simul < 0)) & (np.sign(a.raw) == np.sign(a.predicted_gc))
    step = np.diff(np.sort(a.Time.unique())).min()
    a = a.sort_values(['Memory_Stage', 'ROIs', 'Time']).reset_index(drop=True)
    new_run = (~a.sel.shift(fill_value=False)) | (a.ROIs != a.ROIs.shift()) | \
              (a.Memory_Stage != a.Memory_Stage.shift()) | (a.Time.diff() > step * 1.5)
    rid = (new_run & a.sel).cumsum().where(a.sel)
    a['sel'] = a.sel & (rid.map(rid.value_counts()) >= min_run)
    k = a[a.sel].copy()
    k = trim_arrow_edge_peaks(k, ['Memory_Stage', 'ROIs'], 'predicted_gc', 'se', a.Time.min(), a.Time.max(), min_run=min_run)
    return k, np.sort(a.Time.unique())


fig, axes = plt.subplots(1, len(bands), figsize=(4.2 * len(bands), 3.4), dpi=200, sharey=True)
axes = np.atleast_1d(axes)
rows, summ = [], []
for ax, (b, D) in zip(axes, bands):
    mr = int(os.environ.get(f'MIN_RUN_{b}', MINRUN.get(b, 3)))
    k, times = select(Path(D), mr)
    ms = times * 1000
    for st in STAGES:
        x = k[k.Memory_Stage == st]
        c = x.groupby('Time').ROIs.nunique().reindex(times, fill_value=0)
        ax.plot(ms, c.values, color=COL[st], lw=1.8, marker='o', ms=2.5, label=f'{LAB[st]} ({x.ROIs.nunique()})')
        pk = c.idxmax()
        summ.append((b, st, x.ROIs.nunique(), int(c.max()), round(pk * 1000)))
        rows.append(pd.DataFrame({'band': b, 'stage': st, 'time_ms': ms.round(1), 'n': c.values}))
    ax.set_xlim(0, 1000); ax.set_title(f'{b}', fontsize=10, loc='left')
    ax.set_xlabel('Time after image onset (ms)')
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
    ax.legend(frameon=False, fontsize=7, loc='upper right', title='connections in total', title_fontsize=6.5)
axes[0].set_ylabel('Significant connections')
axes[0].yaxis.get_major_locator().set_params(integer=True)
ymax = max(r.n.max() for r in rows)
axes[0].set_ylim(0, ymax * 1.35)
fig.suptitle(TITLE, fontsize=11, x=0.01, ha='left')
fig.text(0.01, 0.01, 'Per condition: stage spline simultaneous band excludes 0, sign agrees with the raw mean across patients, '
         'minimum run Delta 4 / Theta 2 / Alpha 1 time points, edge rule; no correction across connections.',
         fontsize=6.5, color='0.4')
fig.tight_layout(rect=(0, 0.04, 1, 0.95))
fig.savefig(out)
pd.concat(rows).pivot_table(index='time_ms', columns=['band', 'stage'], values='n').to_csv(out.with_suffix('.csv'))
for r in summ:
    print(f'{r[0]:6s} {r[1]:7s} connections {r[2]:3d}  peak {r[3]:3d} at {r[4]} ms')
