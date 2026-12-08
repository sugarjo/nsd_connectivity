"""Shared flatmap geometry: left-hemisphere fs_LR 32k flat surface, Glasser MMP labels,
broad-region node positions."""
import numpy as np, pandas as pd, nibabel as nib
from pathlib import Path
import matplotlib.colors as mcolors

import importlib.util
# hcp_utils data files (atlas + fs_LR 32k surfaces); located without importing the package,
# whose import fails with recent nibabel versions
PK = Path(importlib.util.find_spec('hcp_utils').origin).parent / 'data'
HERE = Path(__file__).parent

flat = nib.load(PK / 'S1200.L.flat.32k_fs_LR.surf.gii')
XY = flat.darrays[0].data[:, :2].astype(float)
FACES = flat.darrays[1].data

z = np.load(PK / 'mmp_1.0.npz', allow_pickle=True)
vinfo = np.load(PK / 'fMRI_vertex_info_32k.npz')
grayl = vinfo['grayl']
vlab = np.zeros(len(XY), int)                      # 0 = medial wall
vlab[grayl] = z['map_all'][:len(grayl)]
labels = [str(l) for l in z['labels']]
parcel_id = {l[2:]: i for i, l in enumerate(labels) if l.startswith('L_')}

import os
# parcel -> ROI mapping; FLATMAP_G2R can point to another mapping (e.g. for a different dataset)
g2r = pd.read_csv(os.environ.get('FLATMAP_G2R', HERE / 'glasser_to_region.csv')).set_index('glasser').region.to_dict()
SUBCORT_PARCEL = {'Amygdala': 'Amygdala', 'Hippocampus': 'Hippocampus'}   # subcortical 'parcels' -> structure
SUBCORT = {g2r[g] for g in SUBCORT_PARCEL if g in g2r}   # ROI names of the subcortical structures
REGIONS = sorted(set(g2r.values()))

# vertex -> region index (-1 = no region / medial wall)
reg_idx = {r: i for i, r in enumerate(REGIONS)}
vreg = np.full(len(XY), -1)
for g, r in g2r.items():
    if g in parcel_id:
        vreg[vlab == parcel_id[g]] = reg_idx[r]

# keep only faces fully inside cortex
FACES_CTX = FACES[(vlab[FACES] > 0).all(1)]


def medoid(mask):
    pts = XY[mask]
    c = pts.mean(0)
    return pts[np.argmin(((pts - c) ** 2).sum(1))]


def _boundary_vertices():
    """Vertices on a region border: an edge to a vertex of another region (incl. -1 = unassigned /
    medial wall), or an edge on the flat mesh's cut/outer boundary (used by only one face)."""
    from collections import Counter
    e = np.sort(np.vstack([FACES[:, [0, 1]], FACES[:, [1, 2]], FACES[:, [2, 0]]]), axis=1)
    bnd = np.zeros(len(XY), bool)
    diff = vreg[e[:, 0]] != vreg[e[:, 1]]
    bnd[e[diff].ravel()] = True
    ue, cnt = np.unique(e, axis=0, return_counts=True)
    bnd[ue[cnt == 1].ravel()] = True
    return bnd


def anchor(mask, bnd):
    """Pole of inaccessibility on the mesh: region vertex with maximal distance to its border."""
    from scipy.spatial import cKDTree
    inside = np.where(mask & ~bnd)[0]
    border = np.where(mask & bnd)[0]
    if len(inside) == 0:
        return medoid(mask)
    dist, _ = cKDTree(XY[border]).query(XY[inside])
    return XY[inside[np.argmax(dist)]]


_BND = _boundary_vertices()
NODE = {}
for r in REGIONS:
    if r in SUBCORT:
        continue
    NODE[r] = anchor(vreg == reg_idx[r], _BND)
# Subcortical nodes: placed just off the medial-temporal edge (set in place_subcortical)
H = medoid(vlab == parcel_id['H'])
EC = medoid(vlab == parcel_id['EC'])

xmin, ymin = XY[vlab > 0].min(0)
xmax, ymax = XY[vlab > 0].max(0)


# Display-only fill (as in the coverage map): unsampled parcels that join an ROI's separate pieces into one
# continuous area. Applied when FLATMAP_FILL=1; never used in any analysis.
DISPLAY_FILL = {'EVC': ['V3'], 'PreM': ['55b'], 'IT': ['VMV2', 'VMV3'], 'MT+': ['V4t']}


def apply_display_fill():
    global FACES_CTX, _BND
    for roi, ps in DISPLAY_FILL.items():
        if roi in reg_idx:
            for p_ in ps:
                vreg[vlab == parcel_id[p_]] = reg_idx[roi]
    FACES_CTX = FACES[(vlab[FACES] > 0).all(1)]
    _BND = _boundary_vertices()
    for r in REGIONS:
        if r not in SUBCORT:
            NODE[r] = anchor(vreg == reg_idx[r], _BND)


if os.environ.get('FLATMAP_FILL') == '1':
    apply_display_fill()


def place_subcortical(hip_xy, amy_xy):
    for g, xy in (('Hippocampus', hip_xy), ('Amygdala', amy_xy)):
        if g in g2r:
            NODE[g2r[g]] = np.asarray(xy, float)


def region_colors():
    cmap = mcolors.ListedColormap(
        [mcolors.to_rgba(c) for c in __import__('matplotlib').colormaps['tab20'].colors] +
        [mcolors.to_rgba(c) for c in __import__('matplotlib').colormaps['tab20b'].colors])
    cols = {}
    for i, r in enumerate(REGIONS):
        c = np.array(cmap(i % cmap.N))
        cols[r] = 0.22 * c[:3] + 0.78          # muted pastel
    return cols


def draw_base(ax, cols, labels_on=True, fs=5):
    vc = np.ones((len(XY), 3)) * 0.93
    for r, i in reg_idx.items():
        vc[vreg == i] = cols[r]
    vc[vlab == 0] = 1.0
    # face colour = colour of first vertex; parcels with no region -> light grey
    fc = vc[FACES_CTX[:, 0]]
    import matplotlib.collections as mc
    tris = XY[FACES_CTX]
    pc = mc.PolyCollection(tris, facecolors=fc, edgecolors='none', antialiased=False, zorder=0)
    ax.add_collection(pc)
    # parcel boundaries
    e = np.vstack([FACES_CTX[:, [0, 1]], FACES_CTX[:, [1, 2]], FACES_CTX[:, [2, 0]]])
    b = e[vlab[e[:, 0]] != vlab[e[:, 1]]]
    rb = vreg[b[:, 0]] != vreg[b[:, 1]]
    ax.add_collection(mc.LineCollection(XY[b[~rb]], colors='w', linewidths=0.25, zorder=1))
    ax.add_collection(mc.LineCollection(XY[b[rb]], colors='0.55', linewidths=0.4, zorder=1))
    ax.set_aspect('equal'); ax.axis('off')
