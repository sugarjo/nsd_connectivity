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




def drop_short_region_runs(net, keys=('region',), min_run=3, step=0.03125, edge_peak=None):
    """Keep only runs of >= min_run consecutive time points in which a region's net-flow t keeps the same
    sign (e.g. a single positive time point before a negative stretch is removed). `keys` identify one
    region time series (add the stage/panel column when several are stacked).
    edge_peak=(t_first, t_last): also drop whole runs whose peak |t| lies at t_first or t_last."""
    import numpy as np
    keys = list(keys)
    n = net.sort_values(keys + ['Time']).reset_index(drop=True)
    new = (n[keys] != n[keys].shift()).any(axis=1) | (n.Time.diff() > step * 1.5) \
        | (np.sign(n.t) != np.sign(n.t.shift()))
    rid = new.cumsum()
    keep = rid.map(rid.value_counts()) >= min_run
    if edge_peak is not None:
        k = n[keep].assign(rid=rid[keep], a=lambda x: x.t.abs())
        pk = k.loc[k.groupby('rid').a.idxmax()]
        bad = pk[np.isclose(pk.Time, edge_peak[0]) | np.isclose(pk.Time, edge_peak[1])]
        if len(bad):
            print('  region edge-peak rule dropped:', ', '.join(f'{r.region} ({k[k.rid == r.rid].Time.min() * 1000:.0f}-'
                  f'{k[k.rid == r.rid].Time.max() * 1000:.0f} ms, peak {r.Time * 1000:.0f} ms)' for r in bad.itertuples()))
        keep = keep & ~rid.isin(bad.rid)
    return n[keep].copy()
