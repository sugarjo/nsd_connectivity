"""Contrast New - (Old + Recent)/2 ("New vs familiar") from the spline contrast file.

Estimate = ( (N-O) + (N-R) ) / 2                       (exact)
Var      = ( SE(N-O)^2 + SE(N-R)^2 + 2 Cov ) / 4,
Cov(N-O, N-R) = ( SE(N-O)^2 + SE(N-R)^2 - SE(O-R)^2 ) / 2   (since (N-O) - (N-R) = R - O; exact)
Simultaneous band: estimate +/- crit * SE, crit borrowed from the New-Old and New-Recent contrasts of
the same connection (Crit_Val_Used): 'max' (conservative) and 'mean'.

Writes new_vs_familiar_spline.csv with column names matching pooled_spline.csv
(pooled_gc = contrast estimate) so make_pooled_movie.py can use it.

usage: python new_vs_familiar.py <data_dir> <out_dir>
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

data_dir, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
Z = 1.959964
c = pd.read_csv(data_dir / 'ROIs_all_full_contrast_set.csv', index_col=0)
est = c.pivot_table(index=['ROIs', 'Time'], columns='Contrast', values='Estimate')
se = c.pivot_table(index=['ROIs', 'Time'], columns='Contrast', values='SE')
crit = c.groupby(['ROIs', 'Contrast']).Crit_Val_Used.first().unstack()

v1, v2, v3 = se['New - Old'] ** 2, se['New - Recent'] ** 2, se['Old - Recent'] ** 2
cov = (v1 + v2 - v3) / 2
var = (v1 + v2 + 2 * cov) / 4
assert (var >= 0).all()

P = pd.DataFrame({'pooled_gc': (est['New - Old'] + est['New - Recent']) / 2, 'se': np.sqrt(var)}).reset_index()
P['corr_NO_NR'] = (cov / np.sqrt(v1 * v2)).values
P['lower_ci'] = P.pooled_gc - Z * P.se
P['upper_ci'] = P.pooled_gc + Z * P.se
P['crit_max'] = P.ROIs.map(crit[['New - Old', 'New - Recent']].max(axis=1))
P['crit_mean'] = P.ROIs.map(crit[['New - Old', 'New - Recent']].mean(axis=1))
for k in ['max', 'mean']:
    P[f'lower_simul_{k}'] = P.pooled_gc - P[f'crit_{k}'] * P.se
    P[f'upper_simul_{k}'] = P.pooled_gc + P[f'crit_{k}'] * P.se
    P[f'sig_{k}'] = (P[f'lower_simul_{k}'] > 0) | (P[f'upper_simul_{k}'] < 0)

out_dir.mkdir(parents=True, exist_ok=True)
P.to_csv(out_dir / 'new_vs_familiar_spline.csv', index=False)
print('corr(N-O, N-R): median %.2f' % P.corr_NO_NR.median())
for k in ['max', 'mean']:
    x = P[P[f'sig_{k}']]
    print(f'crit={k}: significant time points {len(x)}, connections {x.ROIs.nunique()}, '
          f'per frame median {x.groupby("Time").size().median() if len(x) else 0:.0f}')
sig_c = c[c.Significant & c.Contrast.isin(['New - Old', 'New - Recent'])]
print('for reference, connections significant in New-Old or New-Recent:', sig_c.ROIs.nunique())
