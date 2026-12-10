"""New vs seen before splines for selected connections (one column per connection).

Top row: New stage spline (ROIs_all_splines.csv) and seen-before spline (= (Old + Recent)/2, tables/familiar_spline.csv),
pointwise 95% CI shaded. Bottom row: contrast New - seen before (tables/new_vs_familiar_spline.csv) with pointwise 95% CI
(shaded), simultaneous band (dashed) and the p x BONF simultaneous band (dotted); time points kept as significant
arrows in the corrected contrast movie (contrast_dominant_new_minus_seen[_bonf3][_fdranova]_cells.csv) marked below.
Positive values = net flow in the direction of the pair label (first ROI -> second ROI).

usage: python plot_nvs_contrast_splines.py <data_dir> <tables_dir> <out.svg|png> <bonf> <pair> [<pair> ...] [fdranova]
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import norm

D, T, out, BONF = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4])
PAIRS = [a for a in sys.argv[5:] if a != 'fdranova']
FDRA = 'fdranova' in sys.argv[5:]
plt.rcParams['svg.fonttype'] = 'none'
COL = {'new': '#01665e', 'seen': '#b35806', 'con': '#542788'}
LAB = {'S1_S2': 'S1'}

sp = pd.read_csv(D / 'ROIs_all_splines.csv', index_col=0)
fam = pd.read_csv(T / 'familiar_spline.csv')
con = pd.read_csv(T / 'new_vs_familiar_spline.csv')
cells = pd.read_csv(T / ('contrast_dominant_new_minus_seen' + (f'_bonf{BONF}' if BONF > 1 else '')
                         + ('_fdranova' if FDRA else '') + '_cells.csv'))
cells = cells[cells.sel]
c_raw = pd.read_csv(D / 'ROIs_all_full_contrast_set.csv', index_col=0)
fdr = c_raw.groupby('ROIs')['FDR_anova.p'].first()

fig, axs = plt.subplots(2, len(PAIRS), figsize=(4.3 * len(PAIRS), 6.2), dpi=200, sharex=True)
axs = np.atleast_2d(axs).reshape(2, len(PAIRS))
for j, pair in enumerate(PAIRS):
    a, b = pair.split('-', 1)
    ax = axs[0, j]
    x = sp[(sp.ROIs == pair) & (sp.Memory_Stage == 'New')].sort_values('Time')
    ax.fill_between(x.Time * 1000, x.lower_ci, x.upper_ci, color=COL['new'], alpha=0.18, lw=0)
    ax.plot(x.Time * 1000, x.predicted_gc, color=COL['new'], lw=2, label='New')
    f = fam[fam.ROIs == pair].sort_values('Time')
    ax.fill_between(f.Time * 1000, f.est - 1.96 * f.se, f.est + 1.96 * f.se, color=COL['seen'], alpha=0.18, lw=0)
    ax.plot(f.Time * 1000, f.est, color=COL['seen'], lw=2, label='Seen before')
    ax.axhline(0, color='0.4', lw=0.7)
    ax.set_title(f'{LAB.get(a, a)} → {LAB.get(b, b)}  (+ = {LAB.get(a, a)} sends)', fontsize=10, loc='left')
    if j == 0:
        ax.set_ylabel('Net GC (spline)'); ax.legend(frameon=False, fontsize=8)

    ax = axs[1, j]
    k = con[con.ROIs == pair].sort_values('Time'); ms = k.Time * 1000
    c0 = k.crit_max.iloc[0]
    neff = np.log(0.95) / np.log1p(-2 * norm.sf(c0))
    c1 = norm.isf((1 - (1 - 0.05 / BONF) ** (1 / neff)) / 2)
    ax.fill_between(ms, k.lower_ci, k.upper_ci, color=COL['con'], alpha=0.18, lw=0, label='pointwise 95% CI')
    ax.plot(ms, k.pooled_gc - c0 * k.se, color=COL['con'], lw=0.8, ls='--', label='simultaneous band')
    ax.plot(ms, k.pooled_gc + c0 * k.se, color=COL['con'], lw=0.8, ls='--')
    ax.plot(ms, k.pooled_gc - c1 * k.se, color=COL['con'], lw=0.8, ls=':', label=f'p × {BONF} (c = {c1:.2f})')
    ax.plot(ms, k.pooled_gc + c1 * k.se, color=COL['con'], lw=0.8, ls=':')
    ax.plot(ms, k.pooled_gc, color=COL['con'], lw=2)
    ax.axhline(0, color='0.4', lw=0.7)
    s = cells[cells.ROIs == pair]
    if len(s):
        lo = ax.get_ylim()[0]
        ax.scatter(s.Time * 1000, np.full(len(s), lo), marker='s', s=14, color='k', zorder=5, clip_on=False,
                   label='significant (corrected)')
    ax.set_title(f'New \u2212 seen before   (c = {c0:.2f} / {c1:.2f};  FDR anova p = {fdr.get(pair, np.nan):.2g})', fontsize=8.5, loc='left',
                 color='0.3')
    ax.set_xlabel('Time after image onset (ms)')
    if j == 0:
        ax.set_ylabel('New − seen before')
        h, l = ax.get_legend_handles_labels()
for ax in axs.ravel():
    ax.set_xlim(0, 1000)
    for s_ in ['top', 'right']: ax.spines[s_].set_visible(False)
fig.tight_layout(rect=(0, 0.06, 1, 1))
fig.legend(h, l, loc='lower center', ncol=4, frameon=False, fontsize=8)
fig.savefig(out)
