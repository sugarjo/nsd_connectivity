import os
import flatmap as F
ABBR = {
    'Amygdala': 'Amy', 'Angular gyrus': 'AnG', 'Anterior Insula': 'aIns',
    'Anterior Opercular Cortex': 'aOp', 'Anterior cingulate cortex': 'ACC',
    'Auditory Cortical Complex': 'Aud', 'Dorsolateral prefrontal cortex': 'dlPFC',
    'Early Visual Cortex': 'EVC', 'Entorhinal Complex': 'EC', 'Hippocampus': 'Hip',
    'IT Cortex': 'IT', 'Inferior Frontal Cortex': 'IFC', 'Inferior Parietal Cortex': 'IPC',
    'Orbitofrontal Cortex': 'OFC', 'Para_Hippocampal Gyrus': 'PHG', 'Parainsular Cortex': 'PaIns',
    'Parieto_Occipital Sulcus': 'POS', 'Posterior Cingulate Cortex': 'PCC',
    'Posterior Insula': 'pIns', 'Posterior Opercular Cortex': 'pOp',
    'Posterior Parietal Group': 'PPG', 'Precuneus': 'PCun', 'Premotor Cortex': 'PMC',
    'Primary Motor Cortex': 'M1', 'Primary Somatosensory Cortex': 'S1',
    'Superior Parietal Cortex': 'SPC', 'Superior Temporal Cortex': 'STC',
    'Supramarginal gyrus': 'SMG', 'Temporal Area 1': 'TA1', 'Temporal Area 2': 'TA2',
    'Temporal Pole': 'TP', 'Temporo_Parieto_Occipital Junction': 'TPOJ',
    'Ventrolateral prefrontal cortex': 'vlPFC'}
DISPLAY_NAME = {'S1_S2': 'S1'}   # display-only renames for the nsd_connectivity dataset
if set(ABBR) != set(F.REGIONS):
    # another dataset/mapping (e.g. nsd_connectivity, whose ROI names are already short): use them as labels
    ABBR = {r: DISPLAY_NAME.get(r, r) for r in F.REGIONS}


def split_pair(lbl):
    for r in F.REGIONS:                       # region names never contain '-'
        if lbl.startswith(r + '-') and lbl[len(r) + 1:] in F.REGIONS:
            return r, lbl[len(r) + 1:]
    raise ValueError(lbl)




def drop_short_region_runs(net, keys=('region',), min_run=3, step=0.03125):
    """Keep only runs of >= min_run consecutive time points in which a region's net-flow t keeps the same
    sign (e.g. a single positive time point before a negative stretch is removed). `keys` identify one
    region time series (add the stage/panel column when several are stacked)."""
    import numpy as np
    keys = list(keys)
    n = net.sort_values(keys + ['Time']).reset_index(drop=True)
    new = (n[keys] != n[keys].shift()).any(axis=1) | (n.Time.diff() > step * 1.5) \
        | (np.sign(n.t) != np.sign(n.t.shift()))
    rid = new.cumsum()
    return n[rid.map(rid.value_counts()) >= min_run].copy()


import numpy as np
import pandas as pd


def trim_edge_peaks(df, win_col, val_col, t0, t1, min_run=3):
    """For each window (rows sharing win_col, sorted by Time) whose largest |val| is at t0 or t1, remove the
    time points from that edge inwards up to (not including) the first trough of |val| (first local minimum
    moving away from the edge); if |val| declines throughout, the whole window goes. Remaining parts shorter
    than min_run are removed too. Returns (boolean keep mask aligned to df.index, list of (window, removed_rows))."""
    keep = pd.Series(True, index=df.index)
    removed = []
    for w, g in df.sort_values('Time').groupby(win_col):
        v = g[val_col].abs().values
        pk = int(np.argmax(v))
        tt = g.Time.values
        if np.isclose(tt[pk], t0):
            i = pk
            while i + 1 < len(v) and v[i + 1] < v[i]:
                i += 1
            cut = g.index[:i] if i + 1 < len(v) else g.index    # trough at i (kept) unless end reached
        elif np.isclose(tt[pk], t1):
            i = pk
            while i - 1 >= 0 and v[i - 1] < v[i]:
                i -= 1
            cut = g.index[i + 1:] if i > 0 else g.index
        else:
            continue
        rest = g.index.difference(cut)
        if len(rest) < min_run:
            cut = g.index
        keep[cut] = False
        removed.append((w, g.loc[cut]))
    return keep, removed


def trim_region_edge_peaks(net, keys, t0, t1, min_run=3, step=0.03125):
    """Region colours: split each region series (keys) into same-sign runs and trim runs whose peak |t| is at
    t0 / t1 from that edge to the first trough of |t| (trim_edge_peaks). Prints what was trimmed."""
    keys = list(keys)
    n = net.sort_values(keys + ['Time']).reset_index(drop=True)
    new = (n[keys] != n[keys].shift()).any(axis=1) | (n.Time.diff() > step * 1.5) | (np.sign(n.t) != np.sign(n.t.shift()))
    n['win'] = new.cumsum()
    keep, removed = trim_edge_peaks(n, 'win', 't', t0, t1, min_run)
    for w, rows in removed:
        g = n[n.win == w]
        lab = ' / '.join(str(g[k].iloc[0]) for k in keys)
        print(f'    region edge-peak trim: {lab}  window {g.Time.min() * 1000:.0f}-{g.Time.max() * 1000:.0f} ms, removed '
              f'{rows.Time.min() * 1000:.0f}-{rows.Time.max() * 1000:.0f} ms' + (' (whole window)' if len(rows) == len(g) else ''))
    return n[keep].drop(columns='win')


# minimum number of consecutive significant time points for a connection (arrow); env MIN_RUN, default 3
ARROW_MIN_RUN = int(os.environ.get('MIN_RUN', 3))


def trim_arrow_edge_peaks(sel, keys, est_col, se_col, t0, t1, min_run=None, step=0.03125):
    """Arrows: split selected cells into windows (consecutive time points per keys) and trim windows whose peak
    |est/se| is at t0 / t1 from that edge to the first trough (trim_edge_peaks). Returns the kept cells."""
    min_run = ARROW_MIN_RUN if min_run is None else min_run
    keys = list(keys)
    k = sel.sort_values(keys + ['Time']).reset_index(drop=True)
    new = (k[keys] != k[keys].shift()).any(axis=1) | (k.Time.diff() > step * 1.5)
    k['win'] = new.cumsum()
    k['z'] = (k[est_col] if os.environ.get('EDGE_ON') == 'est' else k[est_col] / k[se_col]).abs()   # EDGE_ON=est: |estimate|
    keep, removed = trim_edge_peaks(k, 'win', 'z', t0, t1, min_run)
    for w, rows in removed:
        g = k[k.win == w]
        lab = ' / '.join(str(g[c].iloc[0]) for c in keys)
        print(f'    arrow edge-peak trim: {lab}  window {g.Time.min() * 1000:.0f}-{g.Time.max() * 1000:.0f} ms, removed '
              f'{rows.Time.min() * 1000:.0f}-{rows.Time.max() * 1000:.0f} ms' + (' (whole window)' if len(rows) == len(g) else ''))
    return k[keep].drop(columns=['win', 'z'])
