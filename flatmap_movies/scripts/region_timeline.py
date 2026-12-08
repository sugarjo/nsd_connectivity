"""Region x time plot of net flow (sender / receiver) for the pooled-spline result.

Colour = region net-flow t (raw data, stages averaged, t across subjects; computed only from the
connections selected by the pooled spline at that time point), as in gc_pooled_spline_netflow.mp4.
Grey = no selected connections at that time point.
Row order ('onset', default): regions whose first value is positive (initial senders) first, then
initial receivers; within each group by onset time (first time point with a selected connection).
Row order ('peak'): role = sign of t at the region's peak (largest |t|); senders first, then
receivers; within each group by peak time.

usage: python region_timeline.py <tables_dir> <out.png> [onset|peak] [raw|spline|spline_indep] [title]
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, ListedColormap

tables, out = Path(sys.argv[1]), Path(sys.argv[2])
ORDER = sys.argv[3] if len(sys.argv) > 3 else 'onset'   # onset | peak
VALUES = sys.argv[4] if len(sys.argv) > 4 else 'raw'     # raw | spline | spline_indep
TITLE = sys.argv[5] if len(sys.argv) > 5 else None
SPL = VALUES in ('spline', 'spline_indep')
net = pd.read_csv(tables / ('pooled_region_netflow_stats.csv' if not SPL else f'pooled_{VALUES}_region_netflow_stats.csv'))
NMAX = 6.0 if SPL else 5.0   # spline z runs on a narrower range than raw t
plt.rcParams['svg.fonttype'] = 'none'   # editable text in SVG output
LABEL = {  # data labels, with the Glasser-based meaning added where the label is misleading
    'S1_S2': 'S1',   # nsd_connectivity dataset (display rename)
    'Angular gyrus': 'Angular gyrus label (PF/PFm: posterior SMG)',
    'Posterior Parietal Group': 'Posterior Parietal Group (PG: angular gyrus)',
    'Para_Hippocampal Gyrus': 'Parahippocampal gyrus',
    'Parieto_Occipital Sulcus': 'Parieto-occipital sulcus',
    'Temporo_Parieto_Occipital Junction': 'Temporo-parieto-occipital junction',
}

times = np.sort(pd.read_csv(tables / 'pooled_spline.csv', usecols=['Time']).Time.unique())
M = net.pivot(index='region', columns='Time', values='t').reindex(columns=times)

onset = M.notna().idxmax(axis=1)
first = pd.Series({r: M.loc[r, onset[r]] for r in M.index})
peak = M.abs().idxmax(axis=1)                       # time of largest |t|
peak_t = pd.Series({r: M.loc[r, peak[r]] for r in M.index})
key, val = (peak, peak_t) if ORDER == 'peak' else (onset, first)
order = pd.DataFrame({'onset': onset, 'first': first, 'peak': peak, 'peak_t': peak_t})
order['role'] = np.where(val > 0, 'sender', 'receiver')
order['key'] = key
order['grp'] = (order.role == 'receiver').astype(int)
order = order.sort_values(['grp', 'key'], ascending=[True, True])
M = M.loc[order.index]
n_send = int((order.role == 'sender').sum())

ms = times * 1000
dt = (ms[1] - ms[0])
edges = np.r_[ms - dt / 2, ms[-1] + dt / 2]

H = 0.3 * len(M) + 1.6                               # figure height in inches
fig = plt.figure(figsize=(10, H), dpi=200)
LEFT = 0.3 if max(len(LABEL.get(r, r)) for r in M.index) > 12 else 0.1   # short ROI names need less margin
ax = fig.add_axes([LEFT, 0.75 / H, 0.88 - LEFT, 1 - 1.55 / H])
ax.set_facecolor('#e9e9e9')                          # no selected connections
cmap = plt.get_cmap('RdBu_r')
vals = np.ma.masked_invalid(M.clip(-NMAX, NMAX).values)
pcm = ax.pcolormesh(edges, np.arange(len(M) + 1), vals, cmap=cmap, norm=TwoSlopeNorm(0, -NMAX, NMAX), rasterized=False,
                    edgecolors='white', linewidth=0.6)
ax.set_ylim(len(M), 0)
ax.set_yticks(np.arange(len(M)) + 0.5)
ax.set_yticklabels([LABEL.get(r, r) for r in M.index], fontsize=8)
ax.axhline(n_send, color='0.15', lw=1.2)
for y, txt in [(n_send / 2, ('peak' if ORDER == 'peak' else 'initial') + '\nsenders'), (n_send + (len(M) - n_send) / 2, ('peak' if ORDER == 'peak' else 'initial') + '\nreceivers')]:
    ax.text(1.012, 1 - y / len(M), txt, transform=ax.transAxes, va='center', ha='left', fontsize=8.5,
            color='0.25', fontweight='bold')
ax.set_xlim(edges[0], edges[-1])
ax.set_xticks(np.arange(0, 1001, 100))
ax.tick_params(axis='x', labelsize=8)
ax.set_xlabel('Time after image onset (ms)', fontsize=9)
for s in ['top', 'right']:
    ax.spines[s].set_visible(False)
fig.text(0.02, 1 - 0.3 / H, TITLE or ('Net sender / receiver over time, all memory stages combined' + (' (spline values)' if SPL else '')),
         fontsize=11, va='center')

cax = fig.add_axes([0.6, 1 - 0.72 / H, 0.22, 0.09 / H])
cb = fig.colorbar(pcm, cax=cax, orientation='horizontal')
if SPL:
    cb.set_label('Region spline z', fontsize=8.5)
    cax.text(-0.03, 0.5, 'Inputs', transform=cax.transAxes, ha='right', va='center', fontsize=8)
    cax.text(1.03, 0.5, 'Outputs', transform=cax.transAxes, ha='left', va='center', fontsize=8)
else:
    cb.set_label('net flow t  (← receiver | sender →)', fontsize=7.5)
cb.ax.tick_params(labelsize=7, pad=1); cb.ax.xaxis.set_ticks_position('top'); cb.ax.xaxis.set_label_position('top')
fig.text(0.01, 0.12 / H, ({'spline_indep': 'Colour: spline z of the region’s mean signed pooled-spline estimate over its selected '
                            'connections, SE assuming independent connections ',
                            'spline': 'Colour: mean signed pooled-spline z of the region’s selected connections '}.get(VALUES,
                           'Colour: t across subjects of each region’s mean signed GC over its pooled-spline-selected connections '))
         + f'(capped at ±{NMAX:g}). Grey: no selected connections.', fontsize=6.8, color='0.35')
fig.savefig(out)
o = order.assign(onset_ms=(order.onset * 1000).round(0), peak_ms=(order.peak * 1000).round(0))[['role', 'onset_ms', 'first', 'peak_ms', 'peak_t']]
o.to_csv(out.with_suffix('.csv'))
print(o.round(2).to_string())
