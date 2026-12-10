"""Three-panel movie: New | Familiar = (Old + Recent)/2 | New - familiar.

Arrow selection (spline): simultaneous band excludes 0, sign agrees with the raw mean, and >= 3
consecutive such time points. In every panel, significance windows whose peak |estimate/SE| is at t = 0 or
at the last available time point (t = 1.0) are trimmed from that edge to the first trough of |estimate/SE|
(implausibly early / edge effect); the rest of the window is kept if still >= 3 time points.
The same connection x time points are also removed from the New and Familiar panels (other windows of
those connections are kept). In the New and Familiar panels, contrast connections that are not significant
in that condition are drawn in grey (direction/width from that condition's raw t); region colours use only
the significant (black) arrows. Region colours: same-sign runs >= 3 time points; in every panel, runs whose
peak |t| is at t = 0 or t = 1.0 are trimmed the same way (edge to first trough of |t|).
  New      : New stage spline (ROIs_all_splines.csv).
  Familiar : mean of Old and Recent curves. Var = (Var_O + Var_R + 2 Cov_OR)/4 with
             Cov_OR = (Var_O + Var_R - SE(O-R)^2)/2; stage Var from pointwise CI half-width / 1.96
             (approx. ~1%); simultaneous crit = larger of the Old / Recent curves' crit.
  Contrast : New - (Old+Recent)/2 (tables/new_vs_familiar_spline.csv, from new_vs_familiar.py).
Raw data (direction, width, region colour): per subject New, (Old+Recent)/2, and their difference;
t = mean / SE across subjects. Region colour = t of the region's mean signed value over its arrowed
connections (red = net output / more output for New, blue = net input / more input for New).

Comparison 'recent_vs_old' (4th argument): Recent | Old | Recent - Old, with the Recent and Old stage splines and
the model's Old - Recent contrast (sign flipped; SE and simultaneous band taken directly from the contrast file).
Internally the three panel slots keep the names 'New', 'Familiar', 'New - familiar'.

usage: python three_panel_movie.py <data_dir> <tables_dir> <out.mp4> [new_vs_seen|recent_vs_old]
"""
import sys, subprocess, tempfile, shutil
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.collections as mc
import matplotlib.patheffects as pe
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).parent))
import flatmap as F
from make_movie_helpers import ABBR, split_pair, drop_short_region_runs, trim_edge_peaks, trim_region_edge_peaks

data_dir, T, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
COMP = sys.argv[4] if len(sys.argv) > 4 else 'new_vs_seen'
RO = COMP == 'recent_vs_old'
PFX = 'recent_vs_old' if RO else 'three_panel'
SPLINE_VALUES = len(sys.argv) > 5 and sys.argv[5] in ('spline', 'spline_indep')   # display spline z instead of raw t
INDEP = len(sys.argv) > 5 and sys.argv[5] == 'spline_indep'   # region z assuming independent connections
BONF = next((int(x[4:]) for x in sys.argv[6:] if x.startswith('bonf') and x[4:].isdigit()), 1)   # e.g. bonf3: p x 3 for contrasts
FDR_ANOVA = 'fdranova' in sys.argv[6:]   # contrast: keep only connections with FDR_anova.p < .05
ABS_CON = 'abs_contrast' in sys.argv[6:]   # contrast panel regions coloured by |difference| with a sequential colour map
DOM_ARROWS = 'dominant_arrows' in sys.argv[6:]   # contrast arrows: direction & colour from the condition with larger |value|
DOM_COL = {'New': '#01665e', 'Familiar': '#b35806'}   # teal = first condition (Recent / New), orange = second (Old / seen before)
if SPLINE_VALUES:
    PFX += '_spline_indep' if INDEP else '_spline'
if BONF > 1:
    PFX += f'_bonf{BONF}'
if FDR_ANOVA:
    PFX += '_fdranova'
Z, TMAX, NMAX = 1.959964, 10.0, 5.0
MIN_RUN = int(__import__('os').environ.get('MIN_RUN', 3))   # min consecutive significant time points per connection
GREY_ARROW = '0.3'   # contrast-only arrows: between black arrows (0.12) and region borders (0.45)
if SPLINE_VALUES:
    TMAX = NMAX = 6.0   # spline z runs on a narrower range than raw t
F.place_subcortical((185, -150), (135, -150))
SUB_BOX = (110, -168, 100, 36)


def ttest(df, keys, col):
    o = df.groupby(keys)[col].agg(mean='mean', sd='std', n='count').reset_index()
    o['se'] = o.sd / np.sqrt(o.n)
    o['t'] = (o['mean'] / o.se).where(o.se > 0)
    return o


EDGE_ON_EST = __import__('os').environ.get('EDGE_ON') == 'est'


def select(spl, raw_t, edge_rule=False):
    """spl: ROIs, Time, est, sig (+ spline_se if edge_rule).  raw_t: ROIs, Time, mean, t, n.  Returns selected cells.
    edge_rule: drop whole significance windows whose peak |est/se| lies at the first (t=0) or last available
    time point."""
    a = raw_t.merge(spl, on=['ROIs', 'Time'], validate='1:1').sort_values(['ROIs', 'Time']).reset_index(drop=True)
    a['sel'] = a.sig & (np.sign(a.t) == np.sign(a.est))
    step = np.diff(np.sort(a.Time.unique())).min()
    new_run = (~a.sel.shift(fill_value=False)) | (a.ROIs != a.ROIs.shift()) | (a.Time.diff() > step * 1.5)
    rid = (new_run & a.sel).cumsum().where(a.sel)
    a['sel'] = a.sel & (rid.map(rid.value_counts()) >= MIN_RUN)
    a['window'] = rid.where(a.sel)
    if edge_rule:
        t0, t1 = a.Time.min(), a.Time.max()
        # EDGE_ON=est: judge the edge peak (and trough) on |estimate| instead of |estimate/SE|
        k = a[a.sel].assign(z=lambda x: (x.est if EDGE_ON_EST else x.est / x.spline_se).abs())
        keep, removed = trim_edge_peaks(k, 'window', 'z', t0, t1, MIN_RUN)
        for w, rows in removed:
            g = k[k.window == w]
            print(f'    arrow edge-peak trim: {g.ROIs.iloc[0]}  window {g.Time.min() * 1000:.0f}-{g.Time.max() * 1000:.0f} ms, '
                  f'removed {rows.Time.min() * 1000:.0f}-{rows.Time.max() * 1000:.0f} ms' + (' (whole window)' if len(rows) == len(g) else ''))
        dropped = k.loc[~keep, ['ROIs', 'Time']]
        a.loc[k.index[~keep], 'sel'] = False
    else:
        dropped = a.iloc[:0][['ROIs', 'Time']]
    return a[a.sel].copy(), int(a.sig.sum()), dropped


def drop_cells(sel, cells):
    """Remove the given (ROIs, Time) cells, then any remaining runs shorter than MIN_RUN."""
    k = sel.merge(cells.assign(_d=1), on=['ROIs', 'Time'], how='left')
    k = k[k._d.isna()].drop(columns='_d').sort_values(['ROIs', 'Time']).reset_index(drop=True)
    step = 0.03125
    new_run = (k.ROIs != k.ROIs.shift()) | (k.Time.diff() > step * 1.5)
    rid = new_run.cumsum()
    return k[rid.map(rid.value_counts()) >= MIN_RUN].copy()


# ---------- raw subject-level values ----------
d = pd.read_csv(data_dir / 'ROIs_all_data_used.csv', index_col=0)
d = d[d.Time <= 1 + 1e-9]
d['wg'] = d.gc_values * d.weights
s = d.groupby(['ROIs', 'Memory_Stage', 'Time', 'subjID'])[['wg', 'weights']].sum()
w = (s.wg / s.weights).unstack('Memory_Stage')
fam_ = (w['Old'] + w['Recent']) / 2
if RO:   # slots: 'New' = Recent, 'Familiar' = Old, contrast = Recent - Old
    subj = {'New': w['Recent'].rename('gc').reset_index(),
            'Familiar': w['Old'].rename('gc').reset_index(),
            'New − familiar': (w['Recent'] - w['Old']).rename('gc').reset_index()}
else:
    subj = {'New': w['New'].rename('gc').reset_index(),
            'Familiar': fam_.rename('gc').reset_index(),
            'New − familiar': (w['New'] - fam_).rename('gc').reset_index()}

# ---------- spline selections ----------
sp = pd.read_csv(data_dir / 'ROIs_all_splines.csv', index_col=0)
c = pd.read_csv(data_dir / 'ROIs_all_full_contrast_set.csv', index_col=0)
sp['se'] = (sp.upper_ci - sp.lower_ci) / (2 * Z)
sp['crit'] = ((sp.upper_ci_simul - sp.lower_ci_simul) / 2) / sp.se
def stage_spline(stage):
    return sp[sp.Memory_Stage == stage].assign(
        est=lambda x: x.predicted_gc, sig=lambda x: (x.lower_ci_simul > 0) | (x.upper_ci_simul < 0),
        spline_se=lambda x: x.se)[['ROIs', 'Time', 'est', 'sig', 'spline_se']]


new_s = stage_spline('New')

pv = sp.pivot_table(index=['ROIs', 'Time'], columns='Memory_Stage', values=['predicted_gc', 'se'])
crit = sp.groupby(['ROIs', 'Memory_Stage']).crit.mean().unstack()
se_or = c[c.Contrast == 'Old - Recent'].set_index(['ROIs', 'Time']).SE
vo, vr = pv[('se', 'Old')] ** 2, pv[('se', 'Recent')] ** 2
var = (vo + vr + 2 * (vo + vr - se_or ** 2) / 2) / 4
assert (var >= 0).all()
fam_s = pd.DataFrame({'est': (pv[('predicted_gc', 'Old')] + pv[('predicted_gc', 'Recent')]) / 2,
                      'se': np.sqrt(var)}).reset_index()
fam_s['crit'] = fam_s.ROIs.map(crit[['Old', 'Recent']].max(axis=1))
fam_s['lower_simul'] = fam_s.est - fam_s.crit * fam_s.se
fam_s['upper_simul'] = fam_s.est + fam_s.crit * fam_s.se
fam_s['sig'] = (fam_s.lower_simul > 0) | (fam_s.upper_simul < 0)
fam_s.to_csv(T / 'familiar_spline.csv', index=False)

con = pd.read_csv(T / 'new_vs_familiar_spline.csv').rename(columns={'pooled_gc': 'est', 'sig_max': 'sig'})
EDGE_RULE_PANELS = {'New', 'Familiar', 'New \u2212 familiar'}   # arrow windows peaking at t=0 / t=1.0 removed

panels = ['New', 'Familiar', 'New − familiar']
CON_SLOT = 'New − familiar'
spl = {'New': new_s, 'Familiar': fam_s[['ROIs', 'Time', 'est', 'sig', 'se']].rename(columns={'se': 'spline_se'}), 'New − familiar': con[['ROIs', 'Time', 'est', 'sig', 'se']].rename(columns={'se': 'spline_se'})}
if RO:
    ro = c[c.Contrast == 'Old - Recent'].assign(est=lambda x: -x.Estimate, sig=lambda x: x.Significant.astype(bool),
                                                spline_se=lambda x: x.SE)[['ROIs', 'Time', 'est', 'sig', 'spline_se']]
    spl = {'New': stage_spline('Recent'), 'Familiar': stage_spline('Old'), 'New − familiar': ro}
if BONF > 1:
    # Bonferroni across contrasts: p x BONF <=> family-wise alpha 0.05/BONF per connection. The simultaneous critical
    # value c (alpha 0.05) gives an effective number of independent time points, 1-(1-p(c))^N = 0.05; the new critical
    # value gives family-wise alpha 0.05/BONF over those N time points.
    from scipy.stats import norm
    if RO:
        cc = c[c.Contrast == 'Old - Recent'].set_index(['ROIs', 'Time']).Crit_Val_Used
    else:
        cc = con.set_index(['ROIs', 'Time']).crit_max
    k_ = spl[CON_SLOT].copy()
    crit0 = np.array([cc.get((r, t), np.nan) for r, t in zip(k_.ROIs, k_.Time)])
    neff = np.log(0.95) / np.log1p(-2 * norm.sf(crit0))
    crit1 = norm.isf((1 - (1 - 0.05 / BONF) ** (1 / neff)) / 2)
    n_before = int(k_.sig.sum())
    k_['sig'] = (k_.est / k_.spline_se).abs() > crit1
    spl[CON_SLOT] = k_
    print(f'Bonferroni x{BONF} on contrast: critical value median {np.nanmedian(crit0):.2f} -> {np.nanmedian(crit1):.2f}; '
          f'significant time points {n_before} -> {int(k_.sig.sum())}')
if FDR_ANOVA:
    ok = set(c.groupby('ROIs')['FDR_anova.p'].first().loc[lambda x: x < 0.05].index)
    k_ = spl[CON_SLOT].copy()
    n_before = int(k_.sig.sum())
    k_['sig'] = k_.sig & k_.ROIs.isin(ok)
    spl[CON_SLOT] = k_
    print(f'FDR_anova.p < .05: {len(ok)} connections; contrast significant time points {n_before} -> {int(k_.sig.sum())}')
pairs = {p: split_pair(p) for p in subj['New'].ROIs.unique()}
arrows, nets, rawt = {}, {}, {}
TAGS = ({'New': 'recent', 'Familiar': 'old', 'New − familiar': 'recent_minus_old'} if RO else
        {'New': 'new', 'Familiar': 'familiar', 'New − familiar': 'new_minus_familiar'})
times_all = np.sort(subj['New'].Time.unique())
CON_ = 'New \u2212 familiar'
edge_dropped = []
for p in ['New \u2212 familiar', 'New', 'Familiar']:          # contrast first: its edge-dropped windows
    raw_t = ttest(subj[p], ['ROIs', 'Time'], 'gc')            # are also removed from New and Familiar
    print(f'{p}:')
    sel, n0, dropped = select(spl[p], raw_t, edge_rule=p in EDGE_RULE_PANELS)
    if p == 'New \u2212 familiar':
        edge_dropped.append(dropped)
    else:
        n_before = len(sel)
        sel = drop_cells(sel, pd.concat(edge_dropped))
        print(f'  {p}: removed {n_before - len(sel)} time points inside contrast edge-dropped windows')
    if SPLINE_VALUES:
        # display values from the spline: z = estimate / SE (selection above still used the raw sign rule)
        sel = sel.assign(t_raw=sel.t, t=sel.est / sel.spline_se)
        zs = spl[p].set_index(['ROIs', 'Time'])
        rawt[p] = zs.est / zs.spline_se          # grey arrows: that condition's spline z
        x = sel[['ROIs', 'Time', 't', 'est', 'spline_se']].copy()
        x['A'] = x.ROIs.map(lambda q: pairs[q][0]); x['B'] = x.ROIs.map(lambda q: pairs[q][1])
        lg = pd.concat([x.assign(region=x.A, flow=x.t, fe=x.est), x.assign(region=x.B, flow=-x.t, fe=-x.est)])
        if INDEP:
            # region z assuming independent connection splines: mean(signed est) / (sqrt(sum SE^2) / k)
            g_ = lg.assign(v=lg.spline_se ** 2).groupby(['region', 'Time'])
            nt = g_.agg(m=('fe', 'mean'), vs=('v', 'sum'), n=('fe', 'count')).reset_index()
            nt['t'] = nt.m / (np.sqrt(nt.vs) / nt.n)
            nt = nt[['region', 'Time', 't', 'n']]
        else:
            # region colour: mean signed z over the region's arrowed connections (descriptive; n = no. of connections)
            nt = lg.groupby(['region', 'Time']).flow.agg(t='mean', n='count').reset_index()
        nets[p] = drop_short_region_runs(nt)   # same-sign runs >= 3 time points
    else:
        rawt[p] = raw_t.set_index(['ROIs', 'Time']).t
        x = subj[p].merge(sel[['ROIs', 'Time']], on=['ROIs', 'Time'])
        x['A'] = x.ROIs.map(lambda q: pairs[q][0]); x['B'] = x.ROIs.map(lambda q: pairs[q][1])
        lg = pd.concat([x.assign(region=x.A, flow=x.gc), x.assign(region=x.B, flow=-x.gc)])
        per = lg.groupby(['region', 'Time', 'subjID']).flow.mean().reset_index()
        nt = ttest(per, ['region', 'Time'], 'flow')
        nets[p] = drop_short_region_runs(nt[(nt.n >= 2) & nt.t.notna()])   # same-sign runs >= 3 time points
    arrows[p] = sel
    tag = TAGS[p]
    sel.to_csv(T / f'{PFX}_{tag}_selected_cells.csv', index=False)
    print(f'{p}: significant {n0} -> kept {len(sel)} time points, {sel.ROIs.nunique()} connections, '
          f'per frame median {sel.groupby("Time").size().median():.0f}')


# ---------- region edge-peak rule ----------
# Region windows = same-sign runs (>= 3 time points) of a region's net-flow t. In every panel, a window whose
# largest |t| is at t = 0 or t = 1.0 is trimmed from that edge to the first trough of |t| (see trim_edge_peaks).
t_first, t_last = times_all[0], times_all[-1]
for p in panels:
    print(f'  {p}:')
    nets[p] = trim_region_edge_peaks(nets[p], ('region',), t_first, t_last)
    tag = TAGS[p]
    nets[p].to_csv(T / f'{PFX}_{tag}_region_netflow_stats.csv', index=False)

# ---------- figure ----------
times = np.sort(subj['New'].Time.unique())
cmap = plt.get_cmap('RdBu_r'); nnorm = TwoSlopeNorm(0, -NMAX, NMAX)
acmap = matplotlib.colors.LinearSegmentedColormap.from_list('absP', plt.get_cmap('Purples')(np.linspace(0.18, 1, 256)))
anorm = matplotlib.colors.Normalize(0, NMAX)
fig = plt.figure(figsize=(19.2, 6.9), dpi=100)
axes = [fig.add_axes([0.005 + i * 0.333, 0.17, 0.325, 0.72]) for i in range(3)]
face_reg = F.vreg[F.FACES_CTX[:, 0]]
e = np.vstack([F.FACES_CTX[:, [0, 1]], F.FACES_CTX[:, [1, 2]], F.FACES_CTX[:, [2, 0]]])
b = e[F.vlab[e[:, 0]] != F.vlab[e[:, 1]]]
rb = F.vreg[b[:, 0]] != F.vreg[b[:, 1]]
polys, subm = [], []
TITLES = ({'New': 'Recent', 'Familiar': 'Old', 'New − familiar': 'Recent − Old'} if RO else
          {'New': 'New', 'Familiar': 'Seen before  (Old + Recent)/2', 'New − familiar': 'New − seen before'})
for ax, p in zip(axes, panels):
    pc = mc.PolyCollection(F.XY[F.FACES_CTX], facecolors='0.92', edgecolors='none', antialiased=False, zorder=0)
    ax.add_collection(pc); polys.append(pc)
    ax.add_collection(mc.LineCollection(F.XY[b[~rb]], colors='w', linewidths=0.2, alpha=.6, zorder=1))
    ax.add_collection(mc.LineCollection(F.XY[b[rb]], colors='0.45', linewidths=0.45, zorder=1))
    ax.add_patch(FancyBboxPatch(SUB_BOX[:2], SUB_BOX[2], SUB_BOX[3], boxstyle='round,pad=2', fc='0.97', ec='0.5',
                                lw=0.6, ls='--', zorder=1))
    ax.text(SUB_BOX[0] + SUB_BOX[2] / 2, SUB_BOX[1] - 7, 'subcortical', ha='center', va='top', fontsize=7,
            color='0.4', style='italic')
    sm = {}
    for r, xy in F.NODE.items():
        if r in F.SUBCORT:
            sm[r] = ax.plot(*xy, marker='s', ms=14, mfc='0.92', mec='0.3', mew=0.8, zorder=3)[0]
        ax.plot(*xy, marker='o', ms=3, mfc='k', mec='w', mew=0.5, zorder=6)
        ax.text(xy[0], xy[1] + 5 + (4 if r in F.SUBCORT else 0), ABBR[r], ha='center', va='bottom', fontsize=6.5,
                zorder=7, path_effects=[pe.withStroke(linewidth=2, foreground='w')])
    subm.append(sm)
    ax.set_aspect('equal'); ax.axis('off')
    ax.set_xlim(F.xmin - 8, F.xmax + 8); ax.set_ylim(-172, F.ymax + 6)
    ax.set_title(TITLES[p], fontsize=15, fontweight='bold', pad=2)
fig.text(0.5, 0.955, 'Net Granger causality: ' + ('recent vs old images' if RO else 'new vs seen-before images'),
         ha='center', fontsize=15)
if DOM_ARROWS:
    axes[2].legend(handles=[Line2D([0], [0], color=DOM_COL['New'], lw=2.5, label=('Recent' if RO else 'New') + ' has the larger flow'),
                            Line2D([0], [0], color=DOM_COL['Familiar'], lw=2.5, label=('Old' if RO else 'Seen before') + ' has the larger flow')],
                   loc='lower left', fontsize=7, frameon=False, title='direction from', title_fontsize=7)
for ax_ in axes[:2]:
    ax_.legend(handles=[Line2D([0], [0], color='0.12', lw=2, label='significant in this condition'),
                        Line2D([0], [0], color=GREY_ARROW, lw=1.5, label='in contrast only (not significant here)')],
               loc='lower left', fontsize=7, frameon=False)
fig.text(0.43, 0.065, ('Contrast arrows: direction and colour from whichever condition has the larger |' + ('spline z' if SPLINE_VALUES else 't')
                       + '| on that connection; width = size of the difference.') if DOM_ARROWS else '', ha='center', fontsize=9, color='0.3')
fig.text(0.43, 0.04, 'Arrows: spline simultaneous band excludes 0, sign agrees with the raw mean, ≥3 consecutive time '
         'points; windows peaking at t = 0 or 1.0 trimmed to the first trough; width from '
         + ('spline z = estimate/SE (capped at 6).' if SPLINE_VALUES else 'raw t (capped at 10).')
         + ('' if RO else ' Seen before = (Old + Recent)/2.'),
         ha='center', fontsize=9, color='0.3')
fig.text(0.43, 0.015, ('Region colour: spline z of the region’s mean signed estimate, SE assuming independent connections (capped at ±6; ' if INDEP else
                       'Region colour: mean signed spline z of the region’s arrowed connections (capped at ±6; ' if SPLINE_VALUES else
                       'Region colour: t of the region’s mean signed GC over its arrowed connections (') + 'left, middle: red = '
         'net output, blue = net input; ' + (('right: purple = size of the difference, |' + ('Recent − Old' if RO else 'New − seen before')
         + '|, regardless of direction). Grey = no arrows.') if ABS_CON else
         ('right: red = more output / less input for ' + ('Recent' if RO else 'New') + ', blue = the reverse). Grey = no arrows.')),
         ha='center', fontsize=9, color='0.3')
VLAB = 'region spline z (independence)' if INDEP else 'region mean spline z' if SPLINE_VALUES else 'region net flow t'
YB = 0.018 if DOM_ARROWS else 0.0   # lift bottom widgets to make room for the extra footnote line
cax = fig.add_axes([0.66, 0.1, 0.13, 0.018] if ABS_CON else [0.80, 0.1, 0.15, 0.018])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=nnorm, cmap=cmap), cax=cax, orientation='horizontal')
cb.set_label(('left, middle: ' if ABS_CON else '') + VLAB + '  (← input | output →)', fontsize=8); cb.ax.tick_params(labelsize=7)
cb.ax.xaxis.set_label_position('top')
if ABS_CON:
    cax2 = fig.add_axes([0.83, 0.1, 0.13, 0.018])
    cb2 = fig.colorbar(plt.cm.ScalarMappable(norm=anorm, cmap=acmap), cax=cax2, orientation='horizontal')
    cb2.set_label('right: |' + ('Recent − Old' if RO else 'New − seen before') + '|, ' + VLAB.replace('region ', ''), fontsize=8)
    cb2.ax.tick_params(labelsize=7); cb2.ax.xaxis.set_label_position('top')
tax = fig.add_axes([0.05, 0.11 + YB, 0.5, 0.012] if ABS_CON else [0.05, 0.11 + YB, 0.6, 0.012])
tax.set_xlim(times[0], times[-1]); tax.set_ylim(0, 1); tax.set_yticks([]); tax.tick_params(labelsize=7)
tax.set_facecolor('0.92')
for sp_ in tax.spines.values(): sp_.set_visible(False)
tbar = tax.barh(0.5, 0, height=1, left=times[0], color='0.3')[0]
ttxt = fig.text(0.565 if ABS_CON else 0.665, 0.116 + YB, '', fontsize=13, va='center', family='monospace')
cnt = [ax.text(0.01, 0.99, '', transform=ax.transAxes, va='top', fontsize=8, color='0.3') for ax in axes]

CON = 'New \u2212 familiar'
ga = {p: {t: v for t, v in arrows[p].groupby('Time')} for p in panels}
gn = {p: {t: v.set_index('region').t for t, v in nets[p].groupby('Time')} for p in panels}
tmp = Path(tempfile.mkdtemp())
for fi, t in enumerate(times):
    artists = []
    for ax, p, pc, sm, ct in zip(axes, panels, polys, subm, cnt):
        nt = gn[p].get(t, pd.Series(dtype=float))
        if ABS_CON and p == CON:
            rc = {r: (np.array(acmap(anorm(min(abs(nt[r]), NMAX))))[:3] * 0.85 + 0.15 if r in nt.index
                      else np.array([.92, .92, .92])) for r in F.REGIONS}
        else:
            rc = {r: (np.array(cmap(nnorm(np.clip(nt[r], -NMAX, NMAX))))[:3] * 0.85 + 0.15 if r in nt.index
                      else np.array([.92, .92, .92])) for r in F.REGIONS}
        fc = np.full((len(face_reg), 3), 0.92)
        for i, r in enumerate(F.REGIONS):
            fc[face_reg == i] = rc[r]
        pc.set_facecolors(fc)
        for r, mk in sm.items():
            mk.set_markerfacecolor(rc[r])
        dd = ga[p].get(t, arrows[p].iloc[:0]).assign(a=lambda z: z.t.abs()).sort_values('a')
        for r in dd.itertuples():
            a_, b_ = pairs[r.ROIs]
            col_ = '0.12'
            if DOM_ARROWS and p == CON:
                # direction & colour from whichever condition has the larger |value| on this connection at this time
                va = rawt['New'].get((r.ROIs, t), np.nan); vb = rawt['Familiar'].get((r.ROIs, t), np.nan)
                if np.isfinite(va) or np.isfinite(vb):
                    k_ = 'New' if (np.nan_to_num(abs(va)) >= np.nan_to_num(abs(vb))) else 'Familiar'
                    dv = va if k_ == 'New' else vb
                    col_ = DOM_COL[k_]
                    if dv < 0: a_, b_ = b_, a_
                elif r.t < 0:
                    a_, b_ = b_, a_
            elif r.t < 0:
                a_, b_ = b_, a_
            lw = 0.8 + 3.2 * min(abs(r.t) / TMAX, 1)
            ar = FancyArrowPatch(F.NODE[a_], F.NODE[b_], connectionstyle='arc3,rad=0.18',
                                 arrowstyle=f'-|>,head_length={2.5 + lw:.1f},head_width={1.2 + lw * 0.6:.1f}',
                                 lw=lw, color=col_, alpha=0.85 if col_ == '0.12' else 0.95, shrinkA=4, shrinkB=5, zorder=5)
            ax.add_patch(ar); artists.append(ar)
        n_grey = 0
        if p != CON:   # grey: contrast connections not significant in this condition (direction/width from its raw t)
            cd = ga[CON].get(t, arrows[CON].iloc[:0])
            for q in sorted(set(cd.ROIs) - set(dd.ROIs)):
                tv = rawt[p].get((q, t), np.nan)
                if not np.isfinite(tv) or tv == 0:
                    continue
                a_, b_ = pairs[q]
                if tv < 0: a_, b_ = b_, a_
                lw = 0.5 + 2.0 * min(abs(tv) / TMAX, 1)
                ar = FancyArrowPatch(F.NODE[a_], F.NODE[b_], connectionstyle='arc3,rad=0.18',
                                     arrowstyle=f'-|>,head_length={2.5 + lw:.1f},head_width={1.2 + lw * 0.6:.1f}',
                                     lw=lw, color=GREY_ARROW, alpha=1.0, shrinkA=4, shrinkB=5, zorder=4)
                ax.add_patch(ar); artists.append(ar); n_grey += 1
        ct.set_text(f'{len(dd)} arrows' + (f' (+{n_grey} grey)' if p != CON else ''))
    tbar.set_width(t - times[0]); ttxt.set_text(f't = {t:.3f}')
    fig.savefig(tmp / f'f{fi:03d}.png', dpi=100)
    for a_ in artists: a_.remove()
subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', '4', '-i', str(tmp / 'f%03d.png'),
                '-vf', 'tpad=stop_mode=clone:stop_duration=2,pad=ceil(iw/2)*2:ceil(ih/2)*2',
                '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '18', str(out)], check=True)
shutil.copy(tmp / f'f{len(times) // 2:03d}.png', out.with_suffix('.png'))
print('wrote', out)
