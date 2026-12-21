"""Hierarchical clustering of significant connections on their whole contrast time courses joined across Delta, Theta, Alpha.

Unit = a connection significant (main selection) in at least one band for the contrast.
Feature = [Delta | Theta | Alpha] full contrast spline z, 0-1 s each (3 x 33 points), with ONE sign per connection:
oriented so its strongest significant cell over all bands is positive (the sign relation between bands is kept).
Distance = 1 - Pearson correlation, average linkage; k = best silhouette (k = 2..KMAX, clusters >= MINSIZE).
Null: each band segment of each connection circularly shifted by an independent random lag (same shapes, timing and
cross-band alignment destroyed); the same k-selection is applied and the best silhouette compared (NPERM permutations).

usage: python cluster_contrast_multiband.py <scratch_data_root> <out_prefix> [new_vs_seen|recent_vs_old] [k=N] [kmax=N] [minsize=N] [nperm=N]
  scratch_data_root holds nsd_std/, std_Theta/, std_Alpha/ (ROIs_all_full_contrast_set.csv, recent_vs_old only)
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

ROOT, outp = Path(sys.argv[1]), Path(sys.argv[2])
args = sys.argv[3:]
RO = 'recent_vs_old' in args
K_FIX = next((int(a[2:]) for a in args if a.startswith('k=')), None)
KMAX = next((int(a[5:]) for a in args if a.startswith('kmax=')), 10)
MINSIZE = next((int(a[8:]) for a in args if a.startswith('minsize=')), 3)
# orient=dom: each connection written in the direction of the dominant flow at its strongest significant cell, so that
# + = New (Within day) has the larger flow, - = Seen before (Between days) has the larger flow; condition kept in the feature
DOM = 'orient=dom' in args
# only=new|seen: connections with at least one significant window whose peak is dominated by that condition (a connection
# with windows of both conditions enters both sets); reference cell = strongest such window peak (implies orient=dom)
ONLY = next((a[5:] for a in args if a.startswith('only=')), None)
DOM = DOM or ONLY is not None
NPERM = next((int(a[6:]) for a in args if a.startswith('nperm=')), 500)
BANDS = [('Delta', Path('nsd_connectivity/tables'), ROOT / 'nsd_std'),
         ('Theta', Path('nsd_connectivity/Theta/tables'), ROOT / 'std_Theta'),
         ('Alpha', Path('nsd_connectivity/Alpha/tables'), ROOT / 'std_Alpha')]
LAB = {'new': 'Within day', 'seen': 'Between days'} if RO else {'new': 'New', 'seen': 'Seen before'}
COL = {'new': '#b8251a', 'seen': '#d9a10a'} if RO else {'new': '#01665e', 'seen': '#b35806'}
TITLE = ('Within day vs Between days' if RO else 'New vs seen before')
if ONLY: TITLE += f' \u2014 connections with {LAB[ONLY]}-dominant windows'
SHORT = {'S1_S2': 'S1'}
plt.rcParams['svg.fonttype'] = 'none'
CMAP = (matplotlib.colors.LinearSegmentedColormap.from_list('cond', [COL['seen'], '#f7f7f7', COL['new']]) if DOM else 'RdBu_r')
ZLAB = (f'contrast z in the dominant direction (+ = {LAB["new"]} larger flow, \u2212 = {LAB["seen"]})' if DOM else None)
ORI = (f'oriented by the dominant flow at the strongest significant cell (+ = {LAB["new"]} stronger)' if DOM else None)
times = np.round(np.arange(33) * 0.03125, 5); NT = len(times)

cells, fulls = [], {}
CANON = set(pd.read_csv(BANDS[0][1] / 'new_vs_familiar_spline.csv', usecols=['ROIs']).ROIs)   # Delta pair names
def canon(df, cols):   # pairs named the other way round in a band (Alpha: 26) -> Delta name, net-GC sign flipped
    rev = ~df.ROIs.isin(CANON)
    df.loc[rev, 'ROIs'] = df.loc[rev, 'ROIs'].map(lambda q: '-'.join(q.split('-')[::-1]))
    for c in cols: df.loc[rev, c] = -df.loc[rev, c]
    assert df.ROIs.isin(CANON).all()
    return df
for b, T, DD in BANDS:
    d = pd.read_csv(T / ('contrast_dominant_recent_minus_old_bonf3_fdranova_cells.csv' if RO else
                         'contrast_dominant_new_minus_seen_bonf3_fdranova_cells.csv'))
    d = d[d.sel].assign(band=b, z=lambda x: x.est / x.spline_se)
    cells.append(canon(d[['ROIs', 'Time', 'z', 'dom', 'dom_z', 'band']].copy(), ['z', 'dom_z']))
    if RO:
        f = pd.read_csv(DD / 'ROIs_all_full_contrast_set.csv', usecols=['ROIs', 'Contrast', 'Time', 'Estimate', 'SE'])
        f = f[f.Contrast == 'Old - Recent']; f['zf'] = -f.Estimate / f.SE
    else:
        f = pd.read_csv(T / 'new_vs_familiar_spline.csv', usecols=['ROIs', 'Time', 'pooled_gc', 'se']); f['zf'] = f.pooled_gc / f.se
    f['Time'] = f.Time.round(5); f = canon(f, ['zf'])
    fulls[b] = f.pivot(index='ROIs', columns='Time', values='zf').reindex(columns=times)
C = pd.concat(cells); C['Time'] = C.Time.round(5)

rows = []
for r, g in C.groupby('ROIs'):
    g = g.reset_index(drop=True); k = g.z.abs().idxmax()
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
    a, b_ = r.split('-')
    s, t = (a, b_) if g.loc[k, 'dom_z'] > 0 else (b_, a)
    vec = np.concatenate([fulls[b].loc[r].values for b, _, _ in BANDS]) * sgn
    sig = {b: set(g[g.band == b].Time) for b, _, _ in BANDS}
    rows.append(dict(pair=r, label=f'{SHORT.get(s, s)} \u2192 {SHORT.get(t, t)}', src=s, dst=t, cond=g.loc[k, 'dom'],
                     peak_band=g.loc[k, 'band'], peak_ms=g.loc[k, 'Time'] * 1000, peak_z=abs(g.loc[k, 'z']),
                     bands=''.join(b[0] for b, _, _ in BANDS if sig[b]), n_windows=1, sig=sig, vec=vec))
U = pd.DataFrame(rows)
if DOM:
    bi_ = {b: i for i, (b, _, _) in enumerate(BANDS)}
    pz = [v[bi_[b] * NT + int(round(p / 31.25))] for v, b, p in zip(U.vec, U.peak_band, U.peak_ms)]
    print('orientation check: peak sign agrees with dominant condition in', int(sum((z > 0) == (c == 'new') for z, c in zip(pz, U.cond))), 'of', len(U))
X = np.vstack(U.vec.values)

def best(X):
    D = pdist(X, 'correlation'); Z = linkage(D, 'average'); Dq = squareform(D); sil, ok = {}, {}
    for k in range(2, min(KMAX, len(X) - 1) + 1):
        c = fcluster(Z, k, 'maxclust')
        if len(set(c)) < 2: continue
        sil[k] = silhouette_score(Dq, c, metric='precomputed')
        if np.bincount(c)[1:].min() >= MINSIZE: ok[k] = sil[k]
    return Z, sil, ok
Z, sil, ok = best(X)
K = K_FIX or (max(ok, key=ok.get) if ok else max(sil, key=sil.get))
cl = fcluster(Z, K, 'maxclust')
rng = np.random.default_rng(1)
null = []
for _ in range(NPERM):
    Xn = np.hstack([np.array([np.roll(x, rng.integers(NT)) for x in X[:, i * NT:(i + 1) * NT]]) for i in range(3)])
    _, s_, o_ = best(Xn); null.append(max(o_.values()) if o_ else np.nan)
null = np.array(null); s0 = sil[K]; p = (np.sum(null >= s0) + 1) / (np.sum(~np.isnan(null)) + 1)

# cluster order: by band and time of the largest mean value
def pk_of(m):
    j = int(np.argmax(np.abs(m))); return j // NT, times[j % NT] * 1000
mp = {c: pk_of(X[cl == c].mean(0)) for c in set(cl)}
ren = {c: i + 1 for i, c in enumerate(sorted(mp, key=lambda c: mp[c]))}
U['cluster'] = [ren[c] for c in cl]
U['cluster_peak'] = [f'{BANDS[mp[c][0]][0]} ~{mp[c][1]:.0f} ms' + ((', ' + (LAB['new'] if X[cl == c].mean(0)[mp[c][0] * NT + int(round(mp[c][1] / 31.25))] > 0 else LAB['seen'])) if DOM else '') for c in cl]
CC = plt.get_cmap('tab10')

# ---- figure ----
n = len(U); ms = times * 1000
H = max(5, 0.13 * n + 2.2)
fig = plt.figure(figsize=(15, H), dpi=170)
b0, h0 = 1.0 / H, 1 - 2.0 / H
leaves = list(U.assign(i=range(n)).sort_values(['cluster', 'peak_band', 'peak_ms']).i)
x0, wb, gap = 0.10, 0.17, 0.008
for bi, (b, _, _) in enumerate(BANDS):
    ax = fig.add_axes([x0 + bi * (wb + gap), b0, wb, h0])
    M = X[leaves, bi * NT:(bi + 1) * NT]
    im = ax.pcolormesh(np.r_[ms - 15.625, ms[-1] + 15.625], np.arange(n + 1), M, cmap=CMAP, vmin=-6, vmax=6)
    for y, i in enumerate(leaves):
        st = sorted(U.sig.iloc[i][b])
        if st: ax.scatter(np.array(st) * 1000, np.full(len(st), y + 0.5), s=1.6, c='k', lw=0)
    for y in range(1, n):
        if U.cluster.iloc[leaves[y]] != U.cluster.iloc[leaves[y - 1]]: ax.axhline(y, color='0.15', lw=0.8)
    ax.set_ylim(n, 0); ax.set_xlim(-15.625, 1015.625); ax.set_xticks([0, 500, 1000]); ax.tick_params(labelsize=6.5)
    ax.set_title(b, fontsize=10, fontweight='bold'); ax.set_xlabel('Time (ms)', fontsize=7)
    if bi == 0:
        ax.set_yticks(np.arange(n) + 0.5)
        ax.set_yticklabels([f'{U.label.iloc[i]}  [{U.bands.iloc[i]}]' for i in leaves], fontsize=5)
        for tl, i in zip(ax.get_yticklabels(), leaves): tl.set_color(COL[U.cond.iloc[i]])
    else:
        ax.set_yticks([])
axs = fig.add_axes([x0 + 3 * (wb + gap), b0, 0.01, h0])
for y, i in enumerate(leaves): axs.add_patch(plt.Rectangle((0, y), 1, 1, color=CC((U.cluster.iloc[i] - 1) % 10)))
for c in sorted(U.cluster.unique()):
    ys = [y for y, i in enumerate(leaves) if U.cluster.iloc[i] == c]
    axs.text(1.4, (min(ys) + max(ys) + 1) / 2, f'C{c}', va='center', fontsize=7, color=CC((c - 1) % 10), fontweight='bold')
axs.set_ylim(n, 0); axs.set_xlim(0, 1); axs.axis('off')
# mean profiles: one row of 3 band panels
px0 = x0 + 3 * (wb + gap) + 0.05; pw = (0.985 - px0 - 2 * 0.012) / 3
axes = []
for bi, (b, _, _) in enumerate(BANDS):
    ax = fig.add_axes([px0 + bi * (pw + 0.012), b0 + h0 * 0.5, pw, h0 * 0.42]); axes.append(ax)
    ax.axhline(0, color='0.6', lw=0.5)
    for c in sorted(U.cluster.unique()):
        m = (U.cluster == c).values; ax.plot(ms, X[m, bi * NT:(bi + 1) * NT].mean(0), color=CC((c - 1) % 10), lw=1.5)
    ax.set_title(b, fontsize=8); ax.set_xlim(0, 1000); ax.set_xticks([0, 500, 1000]); ax.tick_params(labelsize=6)
    ax.set_xlabel('Time (ms)', fontsize=6.5)
    for s_ in ['top', 'right']: ax.spines[s_].set_visible(False)
    if bi: ax.set_yticklabels([])
    else: ax.set_ylabel(f'mean z (+ = {LAB["new"]})' if DOM else 'mean oriented z', fontsize=6.5)
lo = min(a.get_ylim()[0] for a in axes); hi = max(a.get_ylim()[1] for a in axes)
for a in axes: a.set_ylim(lo, hi)
leg = []
for c in sorted(U.cluster.unique()):
    m = U.cluster == c; x = U[m]
    bc = ', '.join(f'{b[0]} {int(x.bands.str.contains(b[0]).sum())}' for b, _, _ in BANDS)
    leg.append(Line2D([0], [0], color=CC((c - 1) % 10), lw=2,
                      label=f'C{c} ({x.cluster_peak.iloc[0]}): {m.sum()} conn.; {LAB["new"]} {int((x.cond == "new").sum())}, {LAB["seen"]} {int((x.cond == "seen").sum())}; sig. in {bc}'))
fig.legend(handles=leg, loc='upper left', bbox_to_anchor=(px0 - 0.01, b0 + h0 * 0.4), fontsize=6, frameon=False)
cb = fig.colorbar(im, cax=fig.add_axes([px0, b0 + 0.01, 0.15, 0.1 / H]), orientation='horizontal', extend='both')
cb.set_label(ZLAB or 'contrast z (+ = sign at the strongest significant cell)', fontsize=6.5); cb.ax.tick_params(labelsize=6)
cb.ax.xaxis.set_label_position('top')
fig.text(0.01, 1 - (0.5 if ONLY else 0.35) / H, (f'{TITLE}:\nclustering on Delta + Theta + Alpha time courses (k = {K})' if ONLY else f'{TITLE}: clustering of significant connections on Delta + Theta + Alpha time courses (k = {K})'), fontsize=12)
fig.text(0.01, 1 - (0.85 if ONLY else 0.62) / H, 'silhouette: ' + ', '.join(f'k={k} {v:.2f}' + ('' if k in ok else '*') for k, v in sil.items())
         + f'  (* cluster < {MINSIZE});  null (independent circular shifts per band): median {np.nanmedian(null):.2f}, 95% {np.nanpercentile(null, 95):.2f}, p = {p:.3f}', fontsize=7, color='0.3')
fig.legend(handles=[Patch(color=COL['new'], label=f'{LAB["new"]} stronger'), Patch(color=COL['seen'], label=f'{LAB["seen"]} stronger'),
                    Line2D([], [], ls='', marker='o', ms=2, color='k', label='significant')],
           loc='upper right', bbox_to_anchor=(0.99, 1 - 0.1 / H), fontsize=7, frameon=False, ncol=3, title='label colour (at the strongest significant cell); [bands significant]', title_fontsize=7)
fig.text(0.01, 0.15 / H, 'Feature = full contrast spline z, 0\u20131 s, in each band, joined; one sign per connection' + (f', {ORI}' if DOM else '') + '. 1 \u2212 correlation distance, average linkage; '
         f'k by silhouette (clusters \u2265 {MINSIZE}). Descriptive (connections were selected as significant).', fontsize=6, color='0.4')
for e in ('svg', 'png'): fig.savefig(outp.with_suffix('.' + e))
U.drop(columns=['vec', 'sig']).sort_values(['cluster', 'peak_band', 'peak_ms']).to_csv(outp.with_suffix('.csv'), index=False)
print(f'{TITLE}: {n} connections, k={K}, sil {s0:.2f}, null median {np.nanmedian(null):.2f} 95% {np.nanpercentile(null, 95):.2f} p={p:.3f}; sil', {k: round(v, 2) for k, v in sil.items()}, 'eligible', sorted(ok))
for c in sorted(U.cluster.unique()):
    x = U[U.cluster == c].sort_values(['peak_band', 'peak_ms'])
    print(f'  C{c} ({x.cluster_peak.iloc[0]}): n={len(x)}, {LAB["new"]} {int((x.cond == "new").sum())}, {LAB["seen"]} {int((x.cond == "seen").sum())}; bands ' +
          ', '.join(f'{b[0]} {int(x.bands.str.contains(b[0]).sum())}' for b, _, _ in BANDS))
    print('     ' + '; '.join(f'{l} [{bs}] ({cb_[0]}{p_:.0f})' for l, bs, cb_, p_ in zip(x.label, x.bands, x.peak_band, x.peak_ms)))
