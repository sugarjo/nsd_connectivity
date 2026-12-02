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
assert set(ABBR) == set(F.REGIONS), set(F.REGIONS) ^ set(ABBR)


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
