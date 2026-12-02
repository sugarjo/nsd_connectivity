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


