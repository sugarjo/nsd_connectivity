"""Region x time plots for the three-panel movie: New | Seen before | New - seen before.

Colour = region net-flow t over the significant (black) arrows of gc_new_vs_seen_before_3panel.mp4
(tables/three_panel_*_region_netflow_stats.csv). Grey = no significant connections.
Rows are shared across panels, ordered by the contrast panel: regions whose peak contrast (largest |t|)
is positive (more output / less input for New) first, then negative, each by peak time; regions with
no contrast data last, ordered by their peak in the New / seen-before panels.

Pairwise: add pair=New,Recent or pair=New,Old (with spline_indep bonf3 fdranova) after running pairwise_region_tables.py.

usage: python region_timeline_3panel.py <tables_dir> <out.png> [new_vs_seen|recent_vs_old] [raw|spline|spline_indep] [contrast_only] [order_from=raw|spline|spline_indep] [title=...] [labels=A,B]
  contrast_only: leave out regions without a significant contrast
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

T, out = Path(sys.argv[1]), Path(sys.argv[2])
RO = len(sys.argv) > 3 and sys.argv[3] == 'recent_vs_old'
PFX = 'recent_vs_old' if RO else 'three_panel'
SPLINE_VALUES = len(sys.argv) > 4 and sys.argv[4] in ('spline', 'spline_indep')
INDEP = len(sys.argv) > 4 and sys.argv[4] == 'spline_indep'
if SPLINE_VALUES:
    PFX += '_spline_indep' if INDEP else '_spline'
if 'bonf3' in sys.argv[3:]:
    PFX += '_bonf3'
if 'fdranova' in sys.argv[3:]:
    PFX += '_fdranova'
NMAX = 6.0 if SPLINE_VALUES else 5.0   # spline z runs on a narrower range than raw t
plt.rcParams['svg.fonttype'] = 'none'   # editable text in SVG output
LABEL = {'S1_S2': 'S1',   # nsd_connectivity dataset (display rename)
         'Angular gyrus': 'Angular gyrus label (PF/PFm: posterior SMG)',
         'Posterior Parietal Group': 'Posterior Parietal Group (PG: angular gyrus)',
         'Para_Hippocampal Gyrus': 'Parahippocampal gyrus', 'Parieto_Occipital Sulcus': 'Parieto-occipital sulcus',
         'Temporo_Parieto_Occipital Junction': 'Temporo-parieto-occipital junction'}
tags = ([('recent', 'Recent'), ('old', 'Old'), ('recent_minus_old', 'Recent − Old')] if RO else
        [('new', 'New'), ('familiar', 'Seen before  (Old + Recent)/2'), ('new_minus_familiar', 'New − seen before')])
WHO = 'Recent' if RO else 'New'
# pair=New,Recent | New,Old: tables from pairwise_region_tables.py (pairwise_spline_indep_bonf3_fdranova_*)
PAIR = next((x.split('=', 1)[1].split(',') for x in sys.argv[3:] if x.startswith('pair=')), None)
if PAIR:
    PFX = 'pairwise_spline_indep_bonf3_fdranova'
    tags = [(PAIR[0].lower(), PAIR[0]), (PAIR[1].lower(), PAIR[1]),
            (f'{PAIR[0].lower()}_minus_{PAIR[1].lower()}', f'{PAIR[0]} \u2212 {PAIR[1]}')]
    WHO = PAIR[0]
A, B, C = [t for t, _ in tags]
LABELS = next((x.split('=', 1)[1].split(',') for x in sys.argv[3:] if x.startswith('labels=')), None)
if LABELS:   # custom condition names, e.g. labels=Within day,Between days
    tags = [(tags[0][0], LABELS[0]), (tags[1][0], LABELS[1]), (tags[2][0], f'{LABELS[0]} \u2212 {LABELS[1]}')]
    WHO = LABELS[0]
times = np.sort(pd.read_csv(T / 'familiar_spline.csv', usecols=['Time']).Time.unique())
def load(pfx):
    out_ = {}
    for tag, _ in tags:
        n = pd.read_csv(T / f'{pfx}_{tag}_region_netflow_stats.csv')
        out_[tag] = n.pivot(index='region', columns='Time', values='t').reindex(columns=times)
    return out_


Ms = load(PFX)
# order_from=<raw|spline|spline_indep>: take row order (and add rows) from another value variant, so plots of
# different variants share identical rows
TITLE = next((a.split('=', 1)[1] for a in sys.argv[3:] if a.startswith('title=')), None)
ORDER_FROM = next((a.split('=', 1)[1] for a in sys.argv[3:] if a.startswith('order_from=')), None)
base = 'recent_vs_old' if RO else 'three_panel'
Mo_ = (load(base if ORDER_FROM == 'raw' else f'{base}_{ORDER_FROM}') if ORDER_FROM else Ms)
regions = sorted(set().union(*[set(m.index) for m in list(Ms.values()) + list(Mo_.values())]))
Ms = {k: m.reindex(regions) for k, m in Ms.items()}
Mo_ = {k: m.reindex(regions) for k, m in Mo_.items()}


def peak(M):
    ok = M.notna().any(axis=1)
    pt = M[ok].abs().idxmax(axis=1)
    pv = pd.Series({r: M.loc[r, pt[r]] for r in pt.index})
    return pt, pv


cpt, cpv = peak(Mo_[C])
lpt, _ = peak(pd.concat([Mo_[A].abs(), Mo_[B].abs()]).groupby(level=0).max())
o = pd.DataFrame(index=regions)
o['grp'] = 2
o.loc[cpv.index[cpv > 0], 'grp'] = 0
o.loc[cpv.index[cpv < 0], 'grp'] = 1
o['key'] = [cpt.get(r, np.nan) if o.loc[r, 'grp'] < 2 else lpt.get(r, np.nan) for r in regions]
# split_driver: split each contrast group by what drives the region's peak contrast, from the dominant-condition
# contrast arrows (contrast_dominant_*_cells.csv) over the region's peak run: positive contrast = more output for
# the first condition (first) or more input for the second condition (second); negative = more output for the
# second condition (first) or more input for the first condition (second). Weights = |contrast z|.
SPLIT = 'split_driver' in sys.argv[3:]
o['sub'] = 0
if SPLIT:
    dfile = T / (f"contrast_dominant_{'recent_minus_old' if RO else 'new_minus_seen'}"
                 + ('_bonf3' if 'bonf3' in sys.argv[3:] else '') + ('_fdranova' if 'fdranova' in sys.argv[3:] else '') + '_cells.csv')
    dc = pd.read_csv(dfile); dc = dc[dc.sel]
    dc['zc'] = (dc.est / dc.spline_se).abs()
    ab = dc.ROIs.str.split('-', n=1, expand=True)
    dc['src'] = np.where(dc.dom_z > 0, ab[0], ab[1]); dc['dst'] = np.where(dc.dom_z > 0, ab[1], ab[0])
    for r in o.index[o.grp < 2]:
        row = Mo_[C].loc[r]; sg = np.sign(cpv[r]); i = list(times).index(cpt[r]); lo = hi = i
        while lo > 0 and np.sign(row.iloc[lo - 1]) == sg: lo -= 1
        while hi < len(times) - 1 and np.sign(row.iloc[hi + 1]) == sg: hi += 1
        w = dc[(dc.Time >= times[lo] - 1e-9) & (dc.Time <= times[hi] + 1e-9)]
        out_c, in_c = ('new', 'seen') if sg > 0 else ('seen', 'new')
        w_out = w[(w.dom == out_c) & (w.src == r)].zc.sum(); w_in = w[(w.dom == in_c) & (w.dst == r)].zc.sum()
        # primary: condition panels over the peak run (output of the 'output' condition = its positive region z,
        # input of the 'input' condition = its negative region z); arrows only when both panels are empty there
        cols = times[lo:hi + 1]
        po, pi = (Mo_[A], Mo_[B]) if sg > 0 else (Mo_[B], Mo_[A])
        p_out = po.loc[r, cols].clip(lower=0).sum(); p_in = (-pi.loc[r, cols]).clip(lower=0).sum()
        if p_out + p_in > 0:
            o.loc[r, 'sub'] = 0 if p_out >= p_in else 1; o.loc[r, 'basis'] = 'panels'
        else:
            o.loc[r, 'sub'] = 0 if w_out >= w_in else 1; o.loc[r, 'basis'] = 'arrows'
        o.loc[r, 'p_out'] = p_out; o.loc[r, 'p_in'] = p_in
        o.loc[r, 'w_out'] = w_out; o.loc[r, 'w_in'] = w_in
o = o.sort_values(['grp', 'sub', 'key'])
CONTRAST_ONLY = 'contrast_only' in sys.argv[3:]
if CONTRAST_ONLY:
    o = o[o.grp < 2]
order = list(o.index)
bounds = [int((o.grp == 0).sum()), int((o.grp <= 1).sum())]
sub_bounds = [int(((o.grp == 0) & (o['sub'] == 0)).sum()), int((o.grp == 0).sum() + ((o.grp == 1) & (o['sub'] == 0)).sum())] if SPLIT else []

ms = times * 1000; dt = ms[1] - ms[0]; edges = np.r_[ms - dt / 2, ms[-1] + dt / 2]
ROW_IN = 0.3   # row height in inches (identical across figures)
H = ROW_IN * len(order) + 1.75   # 0.75 in bottom + 1.0 in top margin -> plot height = ROW_IN x rows
fig = plt.figure(figsize=(18, H), dpi=180)
L = 0.19 if max(len(LABEL.get(r, r)) for r in order) > 12 else 0.07   # short ROI names need less margin
G = 0.012
W = (0.925 - L - 2 * G) / 3
axs = [fig.add_axes([L + i * (W + G), 0.75 / H, W, 1 - 1.75 / H]) for i in range(3)]
cmap = plt.get_cmap('RdBu_r'); norm = TwoSlopeNorm(0, -NMAX, NMAX)
for ax, (tag, title) in zip(axs, tags):
    M = Ms[tag].loc[order]
    ax.set_facecolor('#e9e9e9')
    pcm = ax.pcolormesh(edges, np.arange(len(order) + 1), np.ma.masked_invalid(M.clip(-NMAX, NMAX).values), cmap=cmap,
                        norm=norm, edgecolors='white', linewidth=0.5)
    ax.set_ylim(len(order), 0); ax.set_xlim(edges[0], edges[-1])
    ax.set_xticks(np.arange(0, 1001, 200)); ax.tick_params(axis='x', labelsize=8)
    ax.set_xlabel('Time after image onset (ms)', fontsize=9)
    for y in bounds:
        ax.axhline(y, color='0.15', lw=1.1)
    for y in sub_bounds:
        ax.axhline(y, color='0.15', lw=0.8, ls=(0, (3, 2)))
    ax.set_title(title, fontsize=11, loc='left', fontweight='bold')
    for s_ in ['top', 'right']: ax.spines[s_].set_visible(False)
    ax.set_yticks([])
axs[0].set_yticks(np.arange(len(order)) + 0.5)
axs[0].set_yticklabels([LABEL.get(r, r) for r in order], fontsize=8)
grp_lab = [f'more output /\nless input\nfor {WHO}', f'more input /\nless output\nfor {WHO}', 'no significant\ncontrast']
starts = [0] + bounds; ends = bounds + [len(order)]
if SPLIT:
    OTHER = (LABELS[1] if LABELS else 'Old' if RO else 'seen before')
    grp_lab = [f'more output\nfor {WHO}', f'more input\nfor {OTHER}', f'more output\nfor {OTHER}', f'more input\nfor {WHO}']
    cuts = [0, sub_bounds[0], bounds[0], sub_bounds[1], bounds[1]]
    starts, ends = cuts[:-1], cuts[1:]
for lab, a, b in zip(grp_lab, starts, ends):
    if b > a:
        axs[2].text(1.02, 1 - (a + b) / 2 / len(order), lab, transform=axs[2].transAxes, va='center', fontsize=8,
                    color='0.25', fontweight='bold')
fig.text(0.02, 1 - 0.3 / H, TITLE or ('Net sender / receiver over time: ' + (f'{PAIR[0].lower()} vs {PAIR[1].lower()} images' if PAIR else 'recent vs old images' if RO else 'new vs seen-before images')),
         fontsize=13, va='center')
cax = fig.add_axes([0.62, 1 - 0.5 / H, 0.18, 0.09 / H])
cb = fig.colorbar(pcm, cax=cax, orientation='horizontal')
cb.set_label(('spline z, independence' if INDEP else 'mean spline z' if SPLINE_VALUES else 'net flow t') + '   (left, middle: ← receiver | sender →;   right: ← more input for ' + WHO + ' | more output for ' + WHO + ' →)',
             fontsize=7.5)
cb.ax.tick_params(labelsize=7, pad=1); cb.ax.xaxis.set_ticks_position('top'); cb.ax.xaxis.set_label_position('top')
fig.text(0.02, 0.12 / H, ('Colour: spline z of the region’s mean signed estimate over its significant connections, SE assuming independent connections ' if INDEP else
                           'Colour: mean signed spline z (estimate/SE) of the region’s significant connections in that panel ' if SPLINE_VALUES else
                           'Colour: t across subjects of each region’s mean signed GC over its significant connections in that panel ')
         + f'(capped at ±{NMAX:g}), as in the corresponding three-panel movie. Grey: no significant connections. Rows ordered by the '
         + ('contrast panel: sign at peak, then driver (output vs input in the left/middle panels over the peak window; arrows if empty), then peak time.' if SPLIT else 'contrast panel (sign at peak, then peak time)' + (f' of the {ORDER_FROM} version, shared with the other versions.' if ORDER_FROM else '.')), fontsize=7, color='0.35')
fig.savefig(out)
o.assign(contrast_peak_ms=[round(cpt[r] * 1000) if r in cpt.index else np.nan for r in o.index],
         contrast_peak_t=[cpv.get(r, np.nan) for r in o.index]).to_csv(out.with_suffix('.csv'))
print(o.assign(peak_ms=(o.key * 1000).round()).to_string())
