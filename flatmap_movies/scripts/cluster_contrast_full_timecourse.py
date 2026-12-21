"""Hierarchical clustering of the WHOLE contrast time courses of all significant connections (descriptive).

Unit = one connection that is significant at some time (main selection: the cells csv of the contrast movie).
Feature = its full contrast spline z over 0-1 s (33 points, not masked), signed and oriented so that the contrast at the
connection's strongest significant cell is positive (so a connection and its reverse are treated alike and a later
reversal of the effect shows up as negative values). Distance = 1 - Pearson correlation, average linkage.
k = best mean silhouette for k = 2..KMAX among solutions whose clusters all have >= MINSIZE connections.
Each connection is labelled with the direction and dominant condition at its strongest significant cell.

Full contrast:  new_vs_seen   -> <tables>/new_vs_familiar_spline.csv  (pooled_gc / se)
                recent_vs_old -> <data>/ROIs_all_full_contrast_set.csv, 'Old - Recent' with the sign flipped (Estimate / SE)

usage: python cluster_contrast_full_timecourse.py <cells.csv> <full.csv> <out_prefix> <band> [new_vs_seen|recent_vs_old]
                                                  [k=N] [kmax=N] [minsize=N]
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist, squareform
from sklearn.metrics import silhouette_score
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

cells, full, outp, BAND = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4]
args = sys.argv[5:]
RO = 'recent_vs_old' in args
K_FIX = next((int(a[2:]) for a in args if a.startswith('k=')), None)
KMAX = next((int(a[5:]) for a in args if a.startswith('kmax=')), 8)
MINSIZE = next((int(a[8:]) for a in args if a.startswith('minsize=')), 3)
# orient=dom: each connection written in the direction of the dominant flow at its strongest significant cell, so that
# + = New (Within day) has the larger flow, - = Seen before (Between days) has the larger flow; condition kept in the feature
DOM = 'orient=dom' in args
# only=new|seen: connections with at least one significant window whose peak is dominated by that condition (a connection
# with windows of both conditions enters both sets); reference cell = strongest such window peak (implies orient=dom)
ONLY = next((a[5:] for a in args if a.startswith('only=')), None)
DOM = DOM or ONLY is not None
LAB = {'new': 'Within day', 'seen': 'Between days'} if RO else {'new': 'New', 'seen': 'Seen before'}
COL = {'new': '#b8251a', 'seen': '#d9a10a'} if RO else {'new': '#01665e', 'seen': '#b35806'}
TITLE = ('Within day vs Between days' if RO else 'New vs seen before') + f' \u2014 {BAND}'
if ONLY: TITLE += f' \u2014 connections with {LAB[ONLY]}-dominant windows'
SHORT = {'S1_S2': 'S1'}
plt.rcParams['svg.fonttype'] = 'none'
CMAP = (matplotlib.colors.LinearSegmentedColormap.from_list('cond', [COL['seen'], '#f7f7f7', COL['new']]) if DOM else 'RdBu_r')
ZLAB = (f'contrast z in the dominant direction (+ = {LAB["new"]} larger flow, \u2212 = {LAB["seen"]})' if DOM else None)
ORI = (f'oriented by the dominant flow at the strongest significant cell (+ = {LAB["new"]} stronger)' if DOM else None)
times = np.round(np.arange(33) * 0.03125, 5)

d = pd.read_csv(cells)
d = d[d.sel].copy()
d['z'] = d.est / d.spline_se
if RO:
    f = pd.read_csv(full, usecols=['ROIs', 'Contrast', 'Time', 'Estimate', 'SE'])
    f = f[f.Contrast == 'Old - Recent']
    f['zf'] = -f.Estimate / f.SE
else:
    f = pd.read_csv(full, usecols=['ROIs', 'Time', 'pooled_gc', 'se'])
    f['zf'] = f.pooled_gc / f.se
f['Time'] = f.Time.round(5)
F = f.pivot(index='ROIs', columns='Time', values='zf').reindex(columns=times)

rows = []
for r, g in d.groupby('ROIs'):
    k = g.z.abs().idxmax()
    if ONLY:   # window peaks (per band), keep those dominated by ONLY
        g = g.reset_index(drop=True)
        gb = g.assign(_b=g.band if 'band' in g else '').sort_values(['_b', 'Time'])
        run = (gb._b != gb._b.shift()) | (gb.Time.diff() > 0.032)
        pk_ = gb.groupby(run.cumsum()).apply(lambda h: h.z.abs().idxmax(), include_groups=False).values
        ref = [i for i in pk_ if g.loc[i, 'dom'] == ONLY]
        if not ref:
            continue
        k = max(ref, key=lambda i: abs(g.loc[i, 'z']))
    sgn = np.sign(g.loc[k, 'dom_z']) if DOM else np.sign(g.loc[k, 'z'])
    a, b = r.split('-')
    s, t = (a, b) if g.loc[k, 'dom_z'] > 0 else (b, a)
    nwin = 1 + int((np.diff(np.sort(g.Time.values)) > 0.032).sum())
    rows.append(dict(pair=r, label=f'{SHORT.get(s, s)} \u2192 {SHORT.get(t, t)}', src=s, dst=t, cond=g.loc[k, 'dom'],
                     peak_ms=g.loc[k, 'Time'] * 1000, peak_z=abs(g.loc[k, 'z']), n_windows=nwin, n_sig=len(g),
                     sign=sgn, sigt=set(g.Time.round(5)), vec=F.loc[r].values * sgn))
U = pd.DataFrame(rows)
if DOM:   # check: + at the peak <=> New (Within day) stronger
    pz = [v[np.searchsorted(times, round(p / 1000, 5))] for v, p in zip(U.vec, U.peak_ms)]
    print('orientation check: peak sign agrees with dominant condition in', int(sum((z > 0) == (c == 'new') for z, c in zip(pz, U.cond))), 'of', len(U))
# check: full time course reproduces the selected cells
chk = np.nanmax([abs(abs(F.loc[r, round(t, 5)]) - abs(z)) for r, t, z in zip(d.ROIs, d.Time, d.z)])
X = np.vstack(U.vec.values)
D = pdist(X, 'correlation'); Z = linkage(D, 'average'); Dsq = squareform(D)
sil = {k: silhouette_score(Dsq, fcluster(Z, k, 'maxclust'), metric='precomputed')
       for k in range(2, min(KMAX, len(U) - 1) + 1) if len(set(fcluster(Z, k, 'maxclust'))) > 1}
ok = {k: v for k, v in sil.items() if np.bincount(fcluster(Z, k, 'maxclust'))[1:].min() >= MINSIZE}
K = K_FIX or (max(ok, key=ok.get) if ok else max(sil, key=sil.get))
cl = fcluster(Z, K, 'maxclust')
rng = np.random.default_rng(1)
NPERM = next((int(a[6:]) for a in args if a.startswith('nperm=')), 500)
def best_sil(Xn):
    Dn = pdist(Xn, 'correlation'); Zn = linkage(Dn, 'average'); Dq = squareform(Dn); o = []
    for kk in range(2, min(KMAX, len(Xn) - 1) + 1):
        c = fcluster(Zn, kk, 'maxclust')
        if len(set(c)) > 1 and np.bincount(c)[1:].min() >= MINSIZE: o.append(silhouette_score(Dq, c, metric='precomputed'))
    return max(o) if o else np.nan
null = np.array([best_sil(np.array([np.roll(x, rng.integers(X.shape[1])) for x in X])) for _ in range(NPERM)])
P = (np.sum(null >= sil[K]) + 1) / (np.sum(~np.isnan(null)) + 1)
mean_pk = {c: times[np.argmax(np.abs(X[cl == c].mean(0)))] for c in set(cl)}
ren = {c: i + 1 for i, c in enumerate(sorted(mean_pk, key=mean_pk.get))}
U['cluster'] = [ren[c] for c in cl]
U['cluster_peak_ms'] = [mean_pk[c] * 1000 for c in cl]
CC = plt.get_cmap('tab10')

# ---- figure ----
n = len(U); ms = times * 1000
H = max(4.5, 0.17 * n + 1.75)
fig = plt.figure(figsize=(12, H), dpi=180)
b0, h0 = 0.9 / H, 1 - 1.75 / H
leaves = list(U.assign(i=range(n)).sort_values(['cluster', 'peak_ms']).i)
axh = fig.add_axes([0.12, b0, 0.5, h0])
M = X[leaves]
im = axh.pcolormesh(np.r_[ms - 15.625, ms[-1] + 15.625], np.arange(n + 1), M, cmap=CMAP, vmin=-6, vmax=6,
                    edgecolors='white', linewidth=0.3)
for y, i in enumerate(leaves):   # significant cells
    st = sorted(U.sigt.iloc[i])
    axh.scatter(np.array(st) * 1000, np.full(len(st), y + 0.5), s=2.5, c='k', lw=0)
axh.set_ylim(n, 0); axh.set_xlim(-15.625, 1015.625)
axh.set_xticks(np.arange(0, 1001, 200)); axh.tick_params(axis='x', labelsize=7)
axh.set_xlabel('Time after image onset (ms)', fontsize=8)
axh.set_yticks(np.arange(n) + 0.5); axh.set_yticklabels(U.label.values[leaves], fontsize=6.5)
for tl, i in zip(axh.get_yticklabels(), leaves):
    tl.set_color(COL[U.cond.iloc[i]])
axs = fig.add_axes([0.625, b0, 0.012, h0])
for y, i in enumerate(leaves):
    axs.add_patch(plt.Rectangle((0, y), 1, 1, color=CC(U.cluster.iloc[i] - 1)))
for c in sorted(U.cluster.unique()):
    ys = [y for y, i in enumerate(leaves) if U.cluster.iloc[i] == c]
    axs.text(1.3, (min(ys) + max(ys) + 1) / 2, f'C{c}', va='center', fontsize=7, color=CC(c - 1), fontweight='bold')
axs.set_ylim(n, 0); axs.set_xlim(0, 1); axs.axis('off')
for y in range(1, n):
    if U.cluster.iloc[leaves[y]] != U.cluster.iloc[leaves[y - 1]]:
        axh.axhline(y, color='0.2', lw=0.8)
for s_ in ['top', 'right']: axh.spines[s_].set_visible(False)
cb = fig.colorbar(im, cax=fig.add_axes([0.74, b0 + 0.02, 0.15, 0.1 / H]), orientation='horizontal', extend='both')
cb.set_label(ZLAB or 'contrast z (+ = same sign as at the significant peak)', fontsize=6.5); cb.ax.tick_params(labelsize=6)
cb.ax.xaxis.set_label_position('top')
axp = fig.add_axes([0.74, b0 + h0 * 0.38, 0.24, h0 * 0.57])
axp.axhline(0, color='0.6', lw=0.6)
for c in sorted(U.cluster.unique()):
    m = (U.cluster == c).values
    xm = X[m]; mu = xm.mean(0); se = xm.std(0, ddof=1) / np.sqrt(m.sum()) if m.sum() > 1 else 0 * mu
    nn, ns = int((U.cond[m] == 'new').sum()), int((U.cond[m] == 'seen').sum())
    axp.fill_between(ms, mu - se, mu + se, color=CC(c - 1), alpha=0.2, lw=0)
    axp.plot(ms, mu, color=CC(c - 1), lw=1.8,
             label=f'C{c} (peak ~{mean_pk[[k for k, v in ren.items() if v == c][0]] * 1000:.0f} ms): {m.sum()} connections; {LAB["new"]} {nn}, {LAB["seen"]} {ns}')
axp.set_xlim(0, 1000); axp.set_xlabel('Time (ms)', fontsize=7); axp.set_ylabel('mean contrast z, + = ' + LAB['new'] + ' (\u00b1 SE)' if DOM else 'mean oriented contrast z (\u00b1 SE)', fontsize=7)
axp.tick_params(labelsize=6)
for s_ in ['top', 'right']: axp.spines[s_].set_visible(False)
axp.legend(frameon=False, fontsize=6, loc='upper left', bbox_to_anchor=(0, -0.22))
fig.text(0.01, 1 - 0.35 / H, (f'{TITLE}: clustering by time course (k = {K})' if ONLY else f'{TITLE}: clustering of significant connections by whole time course (k = {K})'), fontsize=11)
fig.text(0.01, 1 - 0.6 / H, 'silhouette: ' + ', '.join(f'k={k} {v:.2f}' + ('' if k in ok else '*') for k, v in sil.items()) + f'   (* a cluster with < {MINSIZE} connections);  null (circular shifts): median {np.nanmedian(null):.2f}, 95% {np.nanpercentile(null, 95):.2f}, p = {P:.3f}', fontsize=7, color='0.35')
fig.legend(handles=[Patch(color=COL['new'], label=f'stronger for {LAB["new"]}'),
                    Patch(color=COL['seen'], label=f'stronger for {LAB["seen"]}'),
                    Line2D([], [], ls='', marker='o', ms=2, color='k', label='significant')],
           loc='upper right', bbox_to_anchor=(0.99, 1 - 0.1 / H), fontsize=7, frameon=False, title='label colour (at the peak)', title_fontsize=7, ncol=3)
fig.text(0.01, 0.12 / H, 'Rows ordered by cluster, then peak time; label = direction and stronger condition at the strongest significant cell. Feature = full contrast spline z, 0\u20131 s, '
         + (ORI if DOM else 'signed so that the significant peak is positive') + ';\n1 \u2212 correlation distance, average linkage; '
         f'k by silhouette (clusters \u2265 {MINSIZE} connections). Descriptive only (connections were selected as significant).', fontsize=6, color='0.4')
for e in ('svg', 'png'):
    fig.savefig(outp.with_suffix('.' + e))
U.drop(columns=['vec', 'sigt']).assign(band=BAND).sort_values(['cluster', 'peak_ms']).to_csv(outp.with_suffix('.csv'), index=False)
print(f'{TITLE}: {n} connections, k={K}, max |z| mismatch vs cells {chk:.2g}, sil {sil[K]:.2f} null 95% {np.nanpercentile(null, 95):.2f} p={P:.3f}; silhouette', {k: round(v, 2) for k, v in sil.items()}, 'eligible', sorted(ok))
for c in sorted(U.cluster.unique()):
    x = U[U.cluster == c].sort_values('peak_ms')
    print(f'  C{c} (mean peak {x.cluster_peak_ms.iloc[0]:.0f} ms): n={len(x)}, {LAB["new"]} {int((x.cond == "new").sum())}, '
          f'{LAB["seen"]} {int((x.cond == "seen").sum())}; peaks {x.peak_ms.min():.0f}-{x.peak_ms.max():.0f} ms')
    print('     ' + '; '.join(f'{l} ({("WD" if c_ == "new" else "BD") if RO else LAB[c_][0]}, {p:.0f})'
                              for l, c_, p in zip(x.label, x.cond, x.peak_ms)))
