"""Flatmap of the sampled ROIs: one distinct colour per ROI, unsampled cortex light grey.

Colours come from a large categorical palette (colorcet glasbey) and are assigned so that neighbouring
ROIs on the flatmap get clearly different colours (greedy: each ROI takes the palette colour that is
furthest, in CIELAB, from its already-coloured neighbours). Every ROI is also labelled on the map.

usage: FLATMAP_G2R=<mapping.csv> python sampled_areas_map.py <data_used.csv> <out.png|out.svg> [subjects]
  subjects: label each ROI on the map with its number of subjects
  color_subjects: colour ROIs by number of subjects (sequential scale) instead of one colour per ROI
  The surface is rasterised in vector outputs (SVG/PDF) to keep the file small; text stays vector.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.collections as mc
import matplotlib.patheffects as pe
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.colors import to_rgb
import colorcet as cc
from skimage.color import rgb2lab

sys.path.insert(0, str(Path(__file__).parent))
import flatmap as F

data_used, out = Path(sys.argv[1]), Path(sys.argv[2])
LABEL_SUBJECTS = 'subjects' in sys.argv[3:]
COLOR_SUBJECTS = 'color_subjects' in sys.argv[3:]
DISPLAY_NAME = {'S1_S2': 'S1'}   # display-only renames (ROI names in the data are unchanged)
dn = lambda r: DISPLAY_NAME.get(r, r)
plt.rcParams['svg.fonttype'] = 'none'   # keep text as editable text in SVG

# Display-only fill: unsampled Glasser parcels that join an ROI's separate pieces into one continuous area.
# Bridges were found as the fewest unsampled parcels connecting the pieces on the surface; for EVC the
# anatomical bridge V3 is used instead of V6. These parcels are NOT sampled and are not used in any analysis.
DISPLAY_FILL = {'EVC': ['V3'], 'PreM': ['55b'], 'IT': ['VMV2', 'VMV3'], 'MT+': ['V4t']}
for roi, ps in DISPLAY_FILL.items():
    if roi in F.reg_idx:
        for p_ in ps:
            F.vreg[F.vlab == F.parcel_id[p_]] = F.reg_idx[roi]
F.FACES_CTX = F.FACES[(F.vlab[F.FACES] > 0).all(1)]
F._BND = F._boundary_vertices()          # recompute borders and label anchors with the filled areas
for r in F.REGIONS:
    if r not in F.SUBCORT:
        F.NODE[r] = F.anchor(F.vreg == F.reg_idx[r], F._BND)
F.place_subcortical((185, -150), (135, -150))
SUB_BOX = (110, -168, 100, 36)

# coverage per ROI (subjects, connections)
d = pd.read_csv(data_used, usecols=['subjID', 'ROIs']).drop_duplicates()
d[['A', 'B']] = d.ROIs.str.split('-', n=1, expand=True)
nsub = pd.concat([d.assign(r=d.A), d.assign(r=d.B)]).groupby('r').subjID.nunique()
ncon = {r: d[(d.A == r) | (d.B == r)].ROIs.nunique() for r in F.REGIONS}

# ---------- colour assignment: neighbours get distinct colours ----------
e = np.vstack([F.FACES[:, [0, 1]], F.FACES[:, [1, 2]], F.FACES[:, [2, 0]]])
ra, rb = F.vreg[e[:, 0]], F.vreg[e[:, 1]]
m = (ra >= 0) & (rb >= 0) & (ra != rb)
adj = {r: set() for r in F.REGIONS}
for i, j in set(zip(ra[m], rb[m])):
    adj[F.REGIONS[i]].add(F.REGIONS[j]); adj[F.REGIONS[j]].add(F.REGIONS[i])
for s_ in F.SUBCORT:                      # subcortical squares sit side by side in their box
    adj[s_] |= F.SUBCORT - {s_}
pal = [to_rgb(c) for c in cc.glasbey_category10[:max(40, len(F.REGIONS) + 6)]]
lab = rgb2lab(np.array(pal)[None])[0]
order = sorted(F.REGIONS, key=lambda r: -len(adj[r]))
col, used = {}, set()
for r in order:
    best, bestd = None, -1
    for k in range(len(pal)):
        if k in used:
            continue
        nb = [lab[col[n]] for n in adj[r] if n in col]
        dist = min(np.linalg.norm(lab[k] - x) for x in nb) if nb else 100.0
        if dist > bestd:
            best, bestd = k, dist
    col[r] = best; used.add(best)
COL = {r: pal[k] for r, k in col.items()}
if COLOR_SUBJECTS:   # sequential single-hue scale, one step per subject count
    vmin, vmax = int(nsub.reindex(F.REGIONS).min()), int(nsub.reindex(F.REGIONS).max())
    SCMAP = matplotlib.colors.ListedColormap(plt.get_cmap('Blues')(np.linspace(0.2, 1.0, vmax - vmin + 1)))
    SNORM = matplotlib.colors.BoundaryNorm(np.arange(vmin - 0.5, vmax + 1.5), SCMAP.N)
    COL = {r: SCMAP(SNORM(nsub.get(r, vmin)))[:3] for r in F.REGIONS}

# ---------- figure ----------
fig = plt.figure(figsize=(15, 9.6), dpi=160)
ax = fig.add_axes([0.0, 0.065, 0.70, 0.87])
fc = np.full((len(F.FACES_CTX), 3), 0.90)
face_reg = F.vreg[F.FACES_CTX[:, 0]]
for i, r in enumerate(F.REGIONS):
    fc[face_reg == i] = np.array(COL[r]) * 0.88 + 0.12
ax.add_collection(mc.PolyCollection(F.XY[F.FACES_CTX], facecolors=fc, edgecolors='none', antialiased=False, zorder=0,
                                    rasterized=True))
b = e[F.vlab[e[:, 0]] != F.vlab[e[:, 1]]]
b = b[(F.vlab[b[:, 0]] > 0) & (F.vlab[b[:, 1]] > 0)]
rbd = F.vreg[b[:, 0]] != F.vreg[b[:, 1]]
ax.add_collection(mc.LineCollection(F.XY[b[~rbd]], colors='w', linewidths=0.25, alpha=0.7, zorder=1, rasterized=True))
ax.add_collection(mc.LineCollection(F.XY[b[rbd]], colors='0.25', linewidths=0.6, zorder=1, rasterized=True))
ax.add_patch(FancyBboxPatch(SUB_BOX[:2], SUB_BOX[2], SUB_BOX[3], boxstyle='round,pad=2', fc='0.97', ec='0.5',
                            lw=0.7, ls='--', zorder=1))
ax.text(SUB_BOX[0] + SUB_BOX[2] / 2, SUB_BOX[1] - 7, 'subcortical', ha='center', va='top', fontsize=9, color='0.4',
        style='italic')
for r, xy in F.NODE.items():
    if r in F.SUBCORT:
        ax.add_patch(Rectangle((xy[0] - 9, xy[1] - 9), 18, 18, fc=COL[r], ec='0.2', lw=0.8, zorder=3))
    ax.text(xy[0], xy[1], f'{dn(r)}\n{nsub.get(r, 0)}' if LABEL_SUBJECTS else dn(r), ha='center', va='center',
            fontsize=8.5, fontweight='bold', zorder=7, linespacing=1.0,
            path_effects=[pe.withStroke(linewidth=2.6, foreground='w')])
ax.set_aspect('equal'); ax.axis('off')
ax.set_xlim(F.xmin - 8, F.xmax + 8); ax.set_ylim(-172, F.ymax + 6)
fig.text(0.02, 0.965, f'Sampled regions of interest ({len(F.REGIONS)} ROIs, {d.subjID.nunique()} subjects)'
         + (' \u2014 colour: number of subjects' if COLOR_SUBJECTS else
            ' \u2014 labels: ROI and number of subjects' if LABEL_SUBJECTS else ''),
         fontsize=15)
fig.text(0.02, 0.006, 'Left-hemisphere flatmap (HCP S1200 fs_LR 32k); Glasser MMP1.0 parcels grouped into ROIs; data pooled '
         'across hemispheres. Light grey: parcels not sampled. Labels at each ROI’s most interior point.\n'
         '* Not sampled; added for display only so that the ROI forms one continuous area: '
         + '; '.join(f'{", ".join(v)} ({k})' for k, v in DISPLAY_FILL.items()) + '.',
         fontsize=8, color='0.35')

# legend: swatch, ROI, Glasser parcels, subjects / connections
if COLOR_SUBJECTS:
    cax = fig.add_axes([0.40, 0.905, 0.26, 0.016])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=SNORM, cmap=SCMAP), cax=cax, orientation='horizontal',
                      ticks=range(vmin, vmax + 1))
    cb.set_label('number of subjects', fontsize=9); cb.ax.tick_params(labelsize=8)
    cb.ax.xaxis.set_label_position('top')
lax = fig.add_axes([0.70, 0.05, 0.29, 0.88]); lax.axis('off')
rows = sorted(F.REGIONS, key=lambda r: dn(r).lower())
lax.text(0.0, 1.0, 'ROI', fontsize=8, fontweight='bold', va='top')
lax.text(0.17, 1.0, 'Glasser parcels', fontsize=8, fontweight='bold', va='top')
lax.text(0.86, 1.0, 'subj', fontsize=8, fontweight='bold', va='top', ha='right')
lax.text(1.0, 1.0, 'conn', fontsize=8, fontweight='bold', va='top', ha='right')
dy = 0.97 / (len(rows) + 1)
for k, r in enumerate(rows):
    y = 1.0 - (k + 1.2) * dy
    lax.add_patch(Rectangle((0.0, y - dy * 0.35), 0.035, dy * 0.7, fc=COL[r], ec='0.3', lw=0.4,
                            transform=lax.transAxes))
    lax.text(0.045, y, dn(r), fontsize=7.5, va='center')
    parcels = sorted(g for g, rr in F.g2r.items() if rr == r)
    txt = ', '.join(parcels) + (' + ' + ', '.join(p_ + '*' for p_ in DISPLAY_FILL[r]) if r in DISPLAY_FILL else '')
    if len(txt) > 44:
        txt = txt[:42] + '…'
    lax.text(0.17, y, txt, fontsize=6.6, va='center', color='0.25')
    lax.text(0.86, y, str(nsub.get(r, 0)), fontsize=7.5, va='center', ha='right')
    lax.text(1.0, y, str(ncon.get(r, 0)), fontsize=7.5, va='center', ha='right')
fig.savefig(out, dpi=200)
pd.DataFrame({'roi': [dn(r) for r in rows], 'roi_in_data': rows, 'colour': [matplotlib.colors.to_hex(COL[r]) for r in rows],
              'glasser_parcels': [', '.join(sorted(g for g, rr in F.g2r.items() if rr == r)) for r in rows],
              'subjects': [nsub.get(r, 0) for r in rows], 'connections': [ncon.get(r, 0) for r in rows]}
             ).to_csv(out.with_suffix('.csv'), index=False)
print('wrote', out)
