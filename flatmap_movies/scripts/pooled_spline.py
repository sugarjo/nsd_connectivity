"""Pooled (stage-independent) spline with pointwise CI and simultaneous band.

pooled_gc = (New + Old + Recent) / 3 of predicted_gc from ROIs_all_splines.csv.
Var(pooled) = (sum Var_i + 2 sum Cov_ij) / 9, where
  Var_i  = (pointwise CI half-width / 1.96)^2           (stage SEs; approx. ~1% since CIs are
                                                         slightly asymmetric)
  Cov_ij = (Var_i + Var_j - SE(i - j)^2) / 2             (SE(i - j) from ROIs_all_full_contrast_set.csv)
Simultaneous band: pooled_gc +/- crit * SE, with crit borrowed from the stage curves of the same
connection (crit = simultaneous half-width / SE): 'max' (conservative) and 'mean' versions.

usage: python pooled_spline.py <data_dir> <out_dir>
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

data_dir, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
Z = 1.959964
s = pd.read_csv(data_dir / 'ROIs_all_splines.csv', index_col=0)
c = pd.read_csv(data_dir / 'ROIs_all_full_contrast_set.csv', index_col=0)

s['se'] = (s.upper_ci - s.lower_ci) / (2 * Z)
s['crit'] = ((s.upper_ci_simul - s.lower_ci_simul) / 2) / s.se
crit = s.groupby(['ROIs', 'Memory_Stage']).crit.mean().unstack()

w = s.pivot_table(index=['ROIs', 'Time'], columns='Memory_Stage', values=['predicted_gc', 'se'])
cs = c.pivot_table(index=['ROIs', 'Time'], columns='Contrast', values='SE')
st = ['New', 'Old', 'Recent']
V = {a: w[('se', a)] ** 2 for a in st}
cov = {(a, b): (V[a] + V[b] - cs[f'{a} - {b}'] ** 2) / 2
       for a, b in [('New', 'Old'), ('New', 'Recent'), ('Old', 'Recent')]}
var = (sum(V.values()) + 2 * sum(cov.values())) / 9
missing = sorted(set(var[var.isna()].index.get_level_values('ROIs')))
if missing:   # connections without contrasts (e.g. not fitted): pooled SE cannot be formed -> left out
    print(f'connections without contrast SEs, left out ({len(missing)}):', missing)
    var = var.dropna()
assert (var >= 0).all(), 'negative pooled variance'

P = pd.DataFrame({'pooled_gc': (sum(w[('predicted_gc', a)] for a in st) / 3).reindex(var.index), 'se': np.sqrt(var)}).reset_index()
P['lower_ci'] = P.pooled_gc - Z * P.se
P['upper_ci'] = P.pooled_gc + Z * P.se
P['crit_max'] = P.ROIs.map(crit.max(axis=1))
P['crit_mean'] = P.ROIs.map(crit.mean(axis=1))
for k in ['max', 'mean']:
    P[f'lower_simul_{k}'] = P.pooled_gc - P[f'crit_{k}'] * P.se
    P[f'upper_simul_{k}'] = P.pooled_gc + P[f'crit_{k}'] * P.se
    P[f'sig_{k}'] = (P[f'lower_simul_{k}'] > 0) | (P[f'upper_simul_{k}'] < 0)

out_dir.mkdir(parents=True, exist_ok=True)
P.to_csv(out_dir / 'pooled_spline.csv', index=False)
for k in ['max', 'mean']:
    x = P[P[f'sig_{k}']]
    print(f'crit={k}: significant time points {len(x)}, connections {x.ROIs.nunique()}')
