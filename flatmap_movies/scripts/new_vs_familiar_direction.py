"""New vs familiar, split into strengthened / weakened flow and output / input change per region.

Familiar = (Old + Recent) / 2. Connections and time points are those selected for
gc_new_vs_familiar_netflow.mp4 (tables/new_vs_familiar_spline_selected_cells.csv: merged spline
contrast's simultaneous band excludes 0, sign agrees with raw difference, >= 3 consecutive time points).

Per connection (pair A-B, time t):
  familiar direction = sign of the familiar raw mean (group level), with t_fam across subjects.
  If |t_fam| < FAM_MIN the familiar direction is unclear -> 'unclassified'.
  Baseline sender S / receiver T follow the familiar direction.
  Per subject: d = (New - familiar) * sign(familiar mean)   -> d > 0: S->T strengthened for New,
                                                             d < 0: S->T weakened for New.
Per region (per subject, then t across subjects):
  output change = mean d over classified connections where the region is the baseline sender
  input change  = mean d over classified connections where the region is the baseline receiver
  (positive = more output / more input for new images).

usage: python new_vs_familiar_direction.py <data_dir> <tables_dir> <movies_dir>
"""
import sys, subprocess, tempfile, shutil
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.collections as mc
import matplotlib.patheffects as pe
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm

sys.path.insert(0, str(Path(__file__).parent))
import flatmap as F
from make_movie_helpers import ABBR, split_pair

data_dir, T, M = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
FAM_MIN, TMAX, NMAX = 1.0, 10.0, 5.0
F.place_subcortical((185, -150), (135, -150))
SUB_BOX = (110, -168, 100, 36)


def ttest(df, keys, col):
    o = df.groupby(keys)[col].agg(mean='mean', sd='std', n='count').reset_index()
    o['se'] = o.sd / np.sqrt(o.n)
    o['t'] = (o['mean'] / o.se).where(o.se > 0)
    o['p'] = 2 * stats.t.sf(o.t.abs(), o.n - 1)
    return o


# ---------- subject-level familiar and difference ----------
d = pd.read_csv(data_dir / 'ROIs_all_data_used.csv', index_col=0)
d = d[d.Time <= 1 + 1e-9]
d['wg'] = d.gc_values * d.weights
s = d.groupby(['ROIs', 'Memory_Stage', 'Time', 'subjID'])[['wg', 'weights']].sum()
w = (s.wg / s.weights).unstack('Memory_Stage')
subj = pd.DataFrame({'fam': (w['Old'] + w['Recent']) / 2, 'diff': w['New'] - (w['Old'] + w['Recent']) / 2}).reset_index()

sel = pd.read_csv(T / 'new_vs_familiar_spline_selected_cells.csv')[['ROIs', 'Time', 't']].rename(columns={'t': 't_diff'})
fam = ttest(subj, ['ROIs', 'Time'], 'fam').rename(columns={'mean': 'fam_mean', 't': 't_fam'})[['ROIs', 'Time', 'fam_mean', 't_fam']]
arr = sel.merge(fam, on=['ROIs', 'Time'])
pairs = {p: split_pair(p) for p in subj.ROIs.unique()}
arr['A'] = arr.ROIs.map(lambda p: pairs[p][0]); arr['B'] = arr.ROIs.map(lambda p: pairs[p][1])
arr['classified'] = arr.t_fam.abs() >= FAM_MIN
fs = np.sign(arr.fam_mean)
arr['S'] = np.where(fs > 0, arr.A, arr.B); arr['R'] = np.where(fs > 0, arr.B, arr.A)
arr['strength'] = np.sign(arr.t_diff) * fs            # +1 strengthened, -1 weakened
arr['kind'] = np.where(~arr.classified, 'unclassified', np.where(arr.strength > 0, 'strengthened', 'weakened'))
arr.to_csv(T / 'new_vs_familiar_direction_cells.csv', index=False)
print(arr.kind.value_counts().to_dict(), '| connections:', arr.ROIs.nunique())

# ---------- region output / input change ----------
c = arr[arr.classified][['ROIs', 'Time', 'S', 'R', 'fam_mean']]
x = subj.merge(c, on=['ROIs', 'Time'])
x['dd'] = x['diff'] * np.sign(x.fam_mean)
out_ = x.groupby(['S', 'Time', 'subjID']).dd.mean().reset_index().rename(columns={'S': 'region'})
in_ = x.groupby(['R', 'Time', 'subjID']).dd.mean().reset_index().rename(columns={'R': 'region'})
reg = pd.concat([ttest(out_, ['region', 'Time'], 'dd').assign(kind='output'),
                 ttest(in_, ['region', 'Time'], 'dd').assign(kind='input')])
reg = reg[(reg.n >= 2) & reg.t.notna()]
reg.to_csv(T / 'new_vs_familiar_direction_region_stats.csv', index=False)

times = np.sort(subj.Time.unique())
cmap = plt.get_cmap('RdBu_r')
nnorm = TwoSlopeNorm(0, -NMAX, NMAX)
KCOL = {'strengthened': '#b2182b', 'weakened': '#2166ac', 'unclassified': '0.55'}

# ---------- movie ----------
fig = plt.figure(figsize=(12, 9.6), dpi=110)
ax = fig.add_axes([0.01, 0.165, 0.98, 0.77])
pc = mc.PolyCollection(F.XY[F.FACES_CTX], facecolors='0.93', edgecolors='none', antialiased=False, zorder=0)
ax.add_collection(pc)
e = np.vstack([F.FACES_CTX[:, [0, 1]], F.FACES_CTX[:, [1, 2]], F.FACES_CTX[:, [2, 0]]])
b = e[F.vlab[e[:, 0]] != F.vlab[e[:, 1]]]
rb = F.vreg[b[:, 0]] != F.vreg[b[:, 1]]
ax.add_collection(mc.LineCollection(F.XY[b[~rb]], colors='w', linewidths=0.25, alpha=.6, zorder=1))
ax.add_collection(mc.LineCollection(F.XY[b[rb]], colors='0.6', linewidths=0.5, zorder=1))
ax.add_patch(FancyBboxPatch(SUB_BOX[:2], SUB_BOX[2], SUB_BOX[3], boxstyle='round,pad=2', fc='0.97', ec='0.5',
                            lw=0.7, ls='--', zorder=1))
ax.text(SUB_BOX[0] + SUB_BOX[2] / 2, SUB_BOX[1] - 7, 'subcortical', ha='center', va='top', fontsize=9, color='0.4',
        style='italic')
GW, GH = 7.0, 7.0                                     # glyph cell size (flat-map units)
glyph = {}
for r, xy in F.NODE.items():
    cells = [Rectangle((xy[0] - GW, xy[1] - GH / 2), GW, GH, fc='white', ec='0.35', lw=0.6, zorder=8),
             Rectangle((xy[0], xy[1] - GH / 2), GW, GH, fc='white', ec='0.35', lw=0.6, zorder=8)]
    for cpatch in cells:
        ax.add_patch(cpatch)
    glyph[r] = cells
    ax.text(xy[0], xy[1] + GH / 2 + 2, ABBR[r], ha='center', va='bottom', fontsize=9, zorder=9,
            path_effects=[pe.withStroke(linewidth=2.5, foreground='w')])
ax.set_aspect('equal'); ax.axis('off')
ax.set_xlim(F.xmin - 8, F.xmax + 8); ax.set_ylim(-172, F.ymax + 6)

fig.text(0.5, 0.965, 'New vs familiar: strengthened / weakened flow', ha='center', fontsize=17)
fig.text(0.5, 0.012, 'Familiar = (Old + Recent)/2. Arrows (connections from gc_new_vs_familiar_netflow) point in the familiar '
         'direction; red = flow stronger for New, blue = weaker;\ngrey dashed = familiar direction unclear (|t| < 1), drawn '
         'in the direction of the difference. Width ∝ |t| of the raw difference (capped at 10).\nGlyph at each region: '
         'left = output change, right = input change (t across subjects; red = more for New, blue = less for New).',
         ha='center', fontsize=8.5, color='0.3')
leg = [Line2D([0], [0], color=KCOL[k], lw=2.5, ls='--' if k == 'unclassified' else '-', label=lab)
       for k, lab in [('strengthened', 'strengthened for New'), ('weakened', 'weakened for New'),
                      ('unclassified', 'familiar direction unclear')]]
ax.legend(handles=leg, loc='lower left', fontsize=9, frameon=False)
# glyph key
kx, ky = F.xmin + 10, F.ymax - 10
for i, lab in enumerate(['out', 'in']):
    ax.add_patch(Rectangle((kx + i * GW * 1.4, ky), GW * 1.4, GH * 1.4, fc='0.85', ec='0.35', lw=0.6, zorder=8))
    ax.text(kx + i * GW * 1.4 + GW * 0.7, ky + GH * 0.7, lab, ha='center', va='center', fontsize=7.5, zorder=9)
ax.text(kx + GW * 3.2, ky + GH * 0.7, 'region glyph', va='center', fontsize=8.5, color='0.3')
cax = fig.add_axes([0.68, 0.1, 0.27, 0.016])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=nnorm, cmap=cmap), cax=cax, orientation='horizontal')
cb.set_label('glyph: output / input change t  (← less for New | more for New →)', fontsize=8.5)
cb.ax.tick_params(labelsize=8); cb.ax.xaxis.set_label_position('top')
tax = fig.add_axes([0.05, 0.108, 0.45, 0.012])
tax.set_xlim(times[0], times[-1]); tax.set_ylim(0, 1); tax.set_yticks([]); tax.tick_params(labelsize=8)
tax.set_facecolor('0.92')
for sp_ in tax.spines.values(): sp_.set_visible(False)
tbar = tax.barh(0.5, 0, height=1, left=times[0], color='0.3')[0]
ttxt = fig.text(0.52, 0.114, '', fontsize=14, va='center', family='monospace')
cnt = ax.text(0.01, 0.95, '', transform=ax.transAxes, va='top', fontsize=10, color='0.3')

ga = {t: v for t, v in arr.groupby('Time')}
gr = {k: v.set_index('region').t for k, v in reg.groupby(['kind', 'Time'])}
tmp = Path(tempfile.mkdtemp())
for fi, t in enumerate(times):
    for r, (co, ci) in glyph.items():
        for cell, kind in [(co, 'output'), (ci, 'input')]:
            v = gr.get((kind, t), pd.Series(dtype=float)).get(r, np.nan)
            cell.set_facecolor(cmap(nnorm(np.clip(v, -NMAX, NMAX))) if np.isfinite(v) else 'white')
    artists = []
    dd = ga.get(t, arr.iloc[:0]).assign(a=lambda z: z.t_diff.abs()).sort_values('a')
    for r in dd.itertuples():
        if r.classified:
            a, b_ = r.S, r.R
        else:
            a, b_ = (r.A, r.B) if r.t_diff > 0 else (r.B, r.A)
        lw = 1.0 + 3.5 * min(abs(r.t_diff) / TMAX, 1)
        ar = FancyArrowPatch(F.NODE[a], F.NODE[b_], connectionstyle='arc3,rad=0.18',
                             arrowstyle=f'-|>,head_length={3 + lw:.1f},head_width={1.5 + lw * 0.6:.1f}',
                             lw=lw, color=KCOL[r.kind], alpha=0.85, shrinkA=7, shrinkB=9, zorder=5,
                             linestyle=(0, (2, 1.5)) if r.kind == 'unclassified' else '-')
        ax.add_patch(ar); artists.append(ar)
    k = dd.kind.value_counts()
    cnt.set_text(f'{len(dd)} arrows  (strengthened: {k.get("strengthened", 0)}, weakened: {k.get("weakened", 0)}, '
                 f'unclear: {k.get("unclassified", 0)})')
    tbar.set_width(t - times[0]); ttxt.set_text(f't = {t:.3f}')
    fig.savefig(tmp / f'f{fi:03d}.png', dpi=110)
    for a_ in artists: a_.remove()
out = M / 'gc_new_vs_familiar_direction.mp4'
subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', '4', '-i', str(tmp / 'f%03d.png'),
                '-vf', 'tpad=stop_mode=clone:stop_duration=2,pad=ceil(iw/2)*2:ceil(ih/2)*2',
                '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '18', str(out)], check=True)
shutil.copy(tmp / f'f{len(times) // 2:03d}.png', out.with_suffix('.png'))
plt.close(fig)
print('wrote', out)

# ---------- region x time: output change | input change ----------
LABEL = {'Angular gyrus': 'Angular gyrus label (PF/PFm: posterior SMG)',
         'Posterior Parietal Group': 'Posterior Parietal Group (PG: angular gyrus)',
         'Para_Hippocampal Gyrus': 'Parahippocampal gyrus', 'Parieto_Occipital Sulcus': 'Parieto-occipital sulcus',
         'Temporo_Parieto_Occipital Junction': 'Temporo-parieto-occipital junction'}
Mo = reg[reg.kind == 'output'].pivot(index='region', columns='Time', values='t').reindex(columns=times)
Mi = reg[reg.kind == 'input'].pivot(index='region', columns='Time', values='t').reindex(columns=times)
regions = sorted(set(Mo.index) | set(Mi.index))
Mo, Mi = Mo.reindex(regions), Mi.reindex(regions)
# order: by which change is strongest (output first), then by its peak time
both = pd.concat({'output': Mo.abs().max(axis=1), 'input': Mi.abs().max(axis=1)}, axis=1).fillna(0)
dom = both.idxmax(axis=1)
pk = pd.Series({r: (Mo if dom[r] == 'output' else Mi).loc[r].abs().idxmax() for r in regions})
o = pd.DataFrame({'dominant': dom, 'peak': pk}).assign(g=lambda z: (z.dominant == 'input').astype(int))
o = o.sort_values(['g', 'peak'])
Mo, Mi = Mo.loc[o.index], Mi.loc[o.index]
n_out = int((o.dominant == 'output').sum())
ms = times * 1000; dt = ms[1] - ms[0]; edges = np.r_[ms - dt / 2, ms[-1] + dt / 2]
H = 0.3 * len(o) + 1.7
fig = plt.figure(figsize=(14, H), dpi=200)
axs = [fig.add_axes([0.22 + i * 0.37, 0.75 / H, 0.34, 1 - 1.65 / H]) for i in range(2)]
for axi, Mx, ttl in zip(axs, [Mo, Mi], ['Output change (as baseline sender)', 'Input change (as baseline receiver)']):
    axi.set_facecolor('#e9e9e9')
    pcm = axi.pcolormesh(edges, np.arange(len(o) + 1), np.ma.masked_invalid(Mx.clip(-NMAX, NMAX).values), cmap=cmap,
                         norm=nnorm, edgecolors='white', linewidth=0.6)
    axi.set_ylim(len(o), 0); axi.set_xlim(edges[0], edges[-1])
    axi.set_xticks(np.arange(0, 1001, 200)); axi.tick_params(axis='x', labelsize=8)
    axi.set_xlabel('Time after image onset (ms)', fontsize=9)
    axi.axhline(n_out, color='0.15', lw=1.2)
    axi.set_title(ttl, fontsize=10, loc='left')
    for s_ in ['top', 'right']: axi.spines[s_].set_visible(False)
axs[0].set_yticks(np.arange(len(o)) + 0.5)
axs[0].set_yticklabels([LABEL.get(r, r) for r in o.index], fontsize=8)
axs[1].set_yticks([])
for y, txt in [(n_out / 2, 'mainly\noutput\nchange'), (n_out + (len(o) - n_out) / 2, 'mainly\ninput\nchange')]:
    axs[1].text(1.02, 1 - y / len(o), txt, transform=axs[1].transAxes, va='center', fontsize=8.5, color='0.25',
                fontweight='bold')
fig.text(0.02, 1 - 0.3 / H, 'New vs familiar: change in output and input per region', fontsize=12, va='center')
cax = fig.add_axes([0.45, 1 - 0.5 / H, 0.2, 0.09 / H])
cb = fig.colorbar(pcm, cax=cax, orientation='horizontal')
cb.set_label('t  (← less for New | more for New →)', fontsize=7.5)
cb.ax.tick_params(labelsize=7, pad=1); cb.ax.xaxis.set_ticks_position('top'); cb.ax.xaxis.set_label_position('top')
fig.text(0.02, 0.12 / H, 'Familiar = (Old+Recent)/2. Output change: mean strengthening (+) / weakening (−) of the '
         'region’s outgoing familiar flows; input change: same for incoming flows. Connections with unclear familiar '
         'direction (|t| < 1) excluded. Grey: no such connections.', fontsize=6.8, color='0.35')
fig.savefig(M / 'region_timeline_new_vs_familiar_direction.png')
o.assign(peak_ms=(o.peak * 1000).round(0)).to_csv(M / 'region_timeline_new_vs_familiar_direction.csv')
print(o.assign(peak_ms=(o.peak * 1000).round(0))[['dominant', 'peak_ms']].to_string())
