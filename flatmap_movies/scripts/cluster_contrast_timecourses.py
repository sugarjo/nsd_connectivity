"""Hierarchical clustering of the time courses of significant contrast connections (descriptive).

Unit = one significant window of one connection (a connection with two separate windows contributes two units).
Feature = |contrast spline z| on the 33-point time grid (0-1 s), inside the window, 0 outside, smoothed with a Gaussian
(sigma = SIG time steps, default 2 = 62.5 ms) so that neighbouring windows are similar (units are grouped by when they
are significant and how their effect rises and falls). Distance = 1 - Pearson correlation, average linkage.
Number of clusters k = best mean silhouette for k = 2..KMAX among solutions whose clusters all have >= MINSIZE units
(default 3); silhouette reported for every k.
Each unit is labelled with its direction and condition at its peak (dominant condition, as in the movies).
Clusters are numbered by the peak time of their mean profile.

usage: python cluster_contrast_timecourses.py <cells.csv> <out_prefix> <band> [new_vs_seen|recent_vs_old] [k=N] [kmax=N]
writes <out_prefix>.svg/.png (dendrogram | unit x time heatmap | cluster mean profiles) and <out_prefix>.csv
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy.spatial.distance import pdist, squareform
from sklearn.metrics import silhouette_score
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

cells, outp, BAND = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
args = sys.argv[4:]
RO = 'recent_vs_old' in args
K_FIX = next((int(a[2:]) for a in args if a.startswith('k=')), None)
KMAX = next((int(a[5:]) for a in args if a.startswith('kmax=')), 8)
SIG = next((float(a[4:]) for a in args if a.startswith('sig=')), 2.0)
MINSIZE = next((int(a[8:]) for a in args if a.startswith('minsize=')), 3)
LAB = {'new': 'Within day', 'seen': 'Between days'} if RO else {'new': 'New', 'seen': 'Seen before'}
COL = {'new': '#b8251a', 'seen': '#d9a10a'} if RO else {'new': '#01665e', 'seen': '#b35806'}
TITLE = ('Within day vs Between days' if RO else 'New vs seen before') + f' \u2014 {BAND}'
SHORT = {'S1_S2': 'S1'}
plt.rcParams['svg.fonttype'] = 'none'

d = pd.read_csv(cells)
d = d[d.sel].sort_values(['ROIs', 'Time']).copy()
d['z'] = (d.est / d.spline_se).abs()
times = np.round(np.arange(33) * 0.03125, 5)
units = []
for r, g in d.groupby('ROIs'):
    run = np.r_[0, np.cumsum(np.diff(g.Time.values) > 0.032)]
    for _, h in g.groupby(run):
        k = h.z.idxmax()
        a, b = r.split('-')
        s, t = (a, b) if h.loc[k, 'dom_z'] > 0 else (b, a)
        v = np.zeros(len(times))
        v[np.searchsorted(times, h.Time.round(5).values)] = h.z.values
        units.append(dict(pair=r, label=f'{SHORT.get(s, s)} \u2192 {SHORT.get(t, t)}', src=s, dst=t, cond=h.loc[k, 'dom'],
                          peak_ms=h.loc[k, 'Time'] * 1000, start_ms=h.Time.min() * 1000, end_ms=h.Time.max() * 1000,
                          peak_z=h.loc[k, 'z'], vec=v))
U = pd.DataFrame(units)
X = np.vstack(U.vec.values)
from scipy.ndimage import gaussian_filter1d
Xs = gaussian_filter1d(X, SIG, axis=1, mode='constant') if SIG > 0 else X
D = pdist(Xs, 'correlation')
Z = linkage(D, 'average')
Dsq = squareform(D)
sil = {k: silhouette_score(Dsq, fcluster(Z, k, 'maxclust'), metric='precomputed')
       for k in range(2, min(KMAX, len(U) - 1) + 1) if len(set(fcluster(Z, k, 'maxclust'))) > 1}
ok = {k: v for k, v in sil.items() if np.bincount(fcluster(Z, k, 'maxclust'))[1:].min() >= MINSIZE}
K = K_FIX or (max(ok, key=ok.get) if ok else max(sil, key=sil.get))
cl = fcluster(Z, K, 'maxclust')
# renumber clusters by the peak time of their mean profile
mean_pk = {c: times[np.argmax(X[cl == c].mean(0))] for c in set(cl)}
order_c = sorted(mean_pk, key=mean_pk.get)
ren = {c: i + 1 for i, c in enumerate(order_c)}
U['cluster'] = [ren[c] for c in cl]
CC = plt.get_cmap('tab10')

# ---- figure ----
n = len(U)
H = max(4.5, 0.17 * n + 1.6)
fig = plt.figure(figsize=(12, H), dpi=180)
b0, h0 = 0.9 / H, 1 - 1.75 / H
# rows: by cluster (ordered by mean-profile peak), then by peak time
leaves = list(U.assign(i=range(n)).sort_values(['cluster', 'peak_ms', 'start_ms']).i)
axh = fig.add_axes([0.12, b0, 0.5, h0])
M = X[leaves]
ms = times * 1000
im = axh.pcolormesh(np.r_[ms - 15.625, ms[-1] + 15.625], np.arange(n + 1), np.ma.masked_equal(M, 0), cmap='Purples',
                    vmin=0, vmax=8, edgecolors='white', linewidth=0.3)
axh.set_facecolor('#efefef'); axh.set_ylim(n, 0); axh.set_xlim(-15.625, 1015.625)
axh.set_xticks(np.arange(0, 1001, 200)); axh.tick_params(axis='x', labelsize=7)
axh.set_xlabel('Time after image onset (ms)', fontsize=8)
axh.set_yticks(np.arange(n) + 0.5)
axh.set_yticklabels(U.label.values[leaves], fontsize=6.5)
for tl, i in zip(axh.get_yticklabels(), leaves):
    tl.set_color(COL[U.cond.iloc[i]])
# cluster colour strip
axs = fig.add_axes([0.625, b0, 0.012, h0])
for y, i in enumerate(leaves):
    axs.add_patch(plt.Rectangle((0, y), 1, 1, color=CC(U.cluster.iloc[i] - 1)))
for c in sorted(U.cluster.unique()):
    ys = [y for y, i in enumerate(leaves) if U.cluster.iloc[i] == c]
    axs.text(1.3, (min(ys) + max(ys) + 1) / 2, f'C{c}', va='center', fontsize=7, color=CC(c - 1), fontweight='bold')
axs.set_ylim(n, 0); axs.set_xlim(0, 1); axs.axis('off')
for y in range(1, n):   # lines between clusters
    if U.cluster.iloc[leaves[y]] != U.cluster.iloc[leaves[y - 1]]:
        axh.axhline(y, color='0.2', lw=0.8)
for s_ in ['top', 'right']: axh.spines[s_].set_visible(False)
cb = fig.colorbar(im, cax=fig.add_axes([0.74, b0 + 0.02, 0.15, 0.1 / H]), orientation='horizontal')
cb.set_label('|contrast z|', fontsize=7); cb.ax.tick_params(labelsize=6)
cb.ax.xaxis.set_label_position('top')
# cluster mean profiles
axp = fig.add_axes([0.74, b0 + h0 * 0.35, 0.24, h0 * 0.6])
for c in sorted(U.cluster.unique()):
    m = U.cluster == c
    xm = X[m.values]
    nn, ns = int((U.cond[m] == 'new').sum()), int((U.cond[m] == 'seen').sum())
    axp.plot(ms, xm.mean(0), color=CC(c - 1), lw=1.8,
             label=f'C{c} (peak ~{times[np.argmax(xm.mean(0))] * 1000:.0f} ms): {m.sum()} windows; {LAB["new"]} {nn}, {LAB["seen"]} {ns}')
axp.set_xlim(0, 1000); axp.set_xlabel('Time (ms)', fontsize=7); axp.set_ylabel('mean |contrast z|', fontsize=7)
axp.tick_params(labelsize=6)
for s_ in ['top', 'right']: axp.spines[s_].set_visible(False)
axp.legend(frameon=False, fontsize=6, loc='upper left', bbox_to_anchor=(0, -0.25))
fig.text(0.01, 1 - 0.35 / H, f'{TITLE}: clustering of significant windows by time course (k = {K})', fontsize=11)
fig.text(0.01, 1 - 0.6 / H, 'silhouette: ' + ', '.join(f'k={k} {v:.2f}' + ('' if k in ok else '*') for k, v in sil.items()) + f'   (* a cluster with < {MINSIZE} windows)', fontsize=7, color='0.35')
fig.legend(handles=[Patch(color=COL['new'], label=f'stronger for {LAB["new"]}'),
                    Patch(color=COL['seen'], label=f'stronger for {LAB["seen"]}')],
           loc='upper right', bbox_to_anchor=(0.99, 1 - 0.1 / H), fontsize=7, frameon=False, title='label colour', title_fontsize=7, ncol=2)
fig.text(0.01, 0.2 / H, f'Rows ordered by cluster, then peak time. Unit = one significant window of one connection; feature = |contrast spline z| inside the window, 0 outside, Gaussian-smoothed (\u03c3 = {SIG * 31.25:.0f} ms); '
         f'\n1 \u2212 correlation distance, average linkage; k by silhouette (clusters \u2265 {MINSIZE} windows). Descriptive only (units were selected as significant).',
         fontsize=6, color='0.4')
for e in ('svg', 'png'):
    fig.savefig(outp.with_suffix('.' + e))
U.drop(columns='vec').assign(band=BAND).sort_values(['cluster', 'peak_ms']).to_csv(outp.with_suffix('.csv'), index=False)
print(f'{TITLE}: {n} windows, k={K}, silhouette', {k: round(v, 2) for k, v in sil.items()}, 'eligible', sorted(ok))
for c in sorted(U.cluster.unique()):
    x = U[U.cluster == c].sort_values('peak_ms')
    print(f'  C{c} (mean peak {mean_pk[order_c[c - 1]] * 1000:.0f} ms): n={len(x)}, {LAB["new"]} {int((x.cond == "new").sum())}, '
          f'{LAB["seen"]} {int((x.cond == "seen").sum())}; peaks {x.peak_ms.min():.0f}-{x.peak_ms.max():.0f} ms')
    print('     ' + '; '.join(f'{l} ({LAB[c_][0] if not RO else ("WD" if c_ == "new" else "BD")}, {p:.0f})'
                              for l, c_, p in zip(x.label, x.cond, x.peak_ms)))
