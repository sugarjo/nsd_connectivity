"""Plot one connection's spline curves for two conditions and their contrast, for several frequency bands.

Top row: the two conditions' splines (pointwise 95% CI shaded light, simultaneous band as dashed lines).
Bottom row: contrast spline (A - B) with pointwise CI and simultaneous band; significant windows marked
(uncorrected, and with p x BONF using the effective-number-of-time-points critical value).
Positive values = net flow in the direction of the pair label (first ROI -> second ROI).

usage: python plot_connection_splines.py <out.svg|png> <pair> <bonf> <band=data_dir> [<band=data_dir> ...]
       e.g. ... AMYG-EVC 3 Delta=/path/nsd_std Theta=/path/std_Theta Alpha=/path/std_Alpha
Condition mapping: A = Recent ("Within day"), B = Old ("Between days"); contrast = -(Old - Recent).
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import norm

out, PAIR, BONF = Path(sys.argv[1]), sys.argv[2], int(sys.argv[3])
BANDS = [a.split('=', 1) for a in sys.argv[4:]]
plt.rcParams['svg.fonttype'] = 'none'
A_LAB, B_LAB = 'Within day', 'Between days'
COL = {'A': '#01665e', 'B': '#b35806'}
src, dst = PAIR.split('-', 1)

fig, axs = plt.subplots(2, len(BANDS), figsize=(4.6 * len(BANDS), 6.4), dpi=200, sharex=True)
axs = np.atleast_2d(axs).reshape(2, len(BANDS))
for j, (band, ddir) in enumerate(BANDS):
    sp = pd.read_csv(Path(ddir) / 'ROIs_all_splines.csv', index_col=0)
    c = pd.read_csv(Path(ddir) / 'ROIs_all_full_contrast_set.csv', index_col=0)
    sp = sp[sp.ROIs == PAIR]
    ax = axs[0, j]
    for key, stage, lab in [('A', 'Recent', A_LAB), ('B', 'Old', B_LAB)]:
        x = sp[sp.Memory_Stage == stage].sort_values('Time')
        ms = x.Time * 1000
        ax.fill_between(ms, x.lower_ci, x.upper_ci, color=COL[key], alpha=0.18, lw=0)
        ax.plot(ms, x.lower_ci_simul, color=COL[key], lw=0.8, ls='--', alpha=0.7)
        ax.plot(ms, x.upper_ci_simul, color=COL[key], lw=0.8, ls='--', alpha=0.7)
        ax.plot(ms, x.predicted_gc, color=COL[key], lw=2, label=lab)
    ax.axhline(0, color='0.4', lw=0.7)
    ax.set_title(band, fontsize=13, fontweight='bold', loc='left')
    if j == 0:
        ax.set_ylabel(f'net GC  ({src} → {dst} positive)', fontsize=9)
        ax.legend(fontsize=8, frameon=False, loc='upper right')

    k = c[(c.ROIs == PAIR) & (c.Contrast == 'Old - Recent')].sort_values('Time')
    est, se, crit = -k.Estimate.values, k.SE.values, k.Crit_Val_Used.values
    neff = np.log(0.95) / np.log1p(-2 * norm.sf(crit))
    crit3 = norm.isf((1 - (1 - 0.05 / BONF) ** (1 / neff)) / 2)
    ms = k.Time.values * 1000
    ax = axs[1, j]
    ax.fill_between(ms, est - 1.959964 * se, est + 1.959964 * se, color='0.5', alpha=0.2, lw=0, label='pointwise 95% CI')
    ax.plot(ms, est - crit * se, color='0.3', lw=0.8, ls='--', label='simultaneous band')
    ax.plot(ms, est + crit * se, color='0.3', lw=0.8, ls='--')
    ax.plot(ms, est - crit3 * se, color='0.3', lw=0.8, ls=':', label=f'simultaneous band, p × {BONF}')
    ax.plot(ms, est + crit3 * se, color='0.3', lw=0.8, ls=':')
    ax.plot(ms, est, color='k', lw=2)
    ax.axhline(0, color='0.4', lw=0.7)
    z = np.abs(est / se)
    lo, hi = ax.get_ylim()
    for mask, yy, colr, lab in [(z > crit, lo + 0.06 * (hi - lo), '0.65', 'significant (uncorrected)'),
                                (z > crit3, lo + 0.02 * (hi - lo), '0.1', f'significant (p × {BONF})')]:
        if mask.any():
            ax.scatter(ms[mask], np.full(mask.sum(), yy), s=10, color=colr, marker='s', label=lab, zorder=5)
    ax.set_ylim(lo, hi)
    ax.set_xlabel('Time after image onset (ms)', fontsize=9)
    if j == 0:
        ax.set_ylabel(f'{A_LAB} − {B_LAB}', fontsize=9)
        ax.legend(fontsize=7, frameon=False, loc='upper right')
    for a in axs[:, j]:
        a.tick_params(labelsize=8)
        for s_ in ['top', 'right']:
            a.spines[s_].set_visible(False)
fig.suptitle(f'{src} → {dst}: {A_LAB} vs {B_LAB} (model splines)', fontsize=14)
fig.tight_layout()
fig.savefig(out)
print('wrote', out)
