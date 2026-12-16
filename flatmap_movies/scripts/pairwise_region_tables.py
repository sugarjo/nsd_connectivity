"""Region net-flow tables for the pairwise contrasts New - Recent and New - Old (input for region_timeline_3panel.py pair=...).

Condition panels (New, Recent, Old): stage spline simultaneous band excludes 0, sign agrees with the raw stage mean,
>= MIN_RUN consecutive time points (Delta 4, Theta 2, Alpha 1), edge rule (EDGE_ON=est).
Contrast panels: the cells of pairwise_contrast_count.py (p x 3 + FDR anova, same rules).
Region value = z of the region's mean signed spline estimate over its significant connections, SE assuming independent
connections (as the other region plots); same-sign runs >= 3 time points; region edge-peak rule.

Writes <tables>/pairwise_spline_indep_bonf3_fdranova_<new|recent|old|new_minus_recent|new_minus_old>_region_netflow_stats.csv

usage: python pairwise_region_tables.py <data_dir> <tables_dir> <pairwise_contrast_cells_<band>.csv> <band>
"""
import sys, os
from pathlib import Path
import numpy as np, pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from make_movie_helpers import split_pair, drop_short_region_runs, trim_region_edge_peaks, trim_arrow_edge_peaks

D, T, CELLS, BAND = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4]
MR = int(os.environ.get(f'MIN_RUN_{BAND}', {'Delta': 4, 'Theta': 2, 'Alpha': 1}.get(BAND, 3)))
os.environ.setdefault('EDGE_ON', 'est')
PFX = 'pairwise_spline_indep_bonf3_fdranova'


def region_z(k, est, se):
    x = k[['ROIs', 'Time']].assign(est=k[est].values, se=k[se].values)
    x['A'] = x.ROIs.map(lambda q: split_pair(q)[0]); x['B'] = x.ROIs.map(lambda q: split_pair(q)[1])
    lg = pd.concat([x.assign(region=x.A, fe=x.est), x.assign(region=x.B, fe=-x.est)]).assign(v=lambda d: d.se ** 2)
    nt = lg.groupby(['region', 'Time']).agg(m=('fe', 'mean'), vs=('v', 'sum'), n=('fe', 'count')).reset_index()
    nt['t'] = nt.m / (np.sqrt(nt.vs) / nt.n)
    nt = drop_short_region_runs(nt[['region', 'Time', 't', 'n']])
    return trim_region_edge_peaks(nt, ('region',), 0.0, 1.0)


# ---- condition panels ----
d = pd.read_csv(D / 'ROIs_all_data_used.csv', index_col=0)
d = d[d.Time <= 1 + 1e-9]
d['wg'] = d.gc_values * d.weights
s = d.groupby(['ROIs', 'Memory_Stage', 'Time', 'subjID'])[['wg', 'weights']].sum()
raw = (s.wg / s.weights).groupby(['ROIs', 'Memory_Stage', 'Time']).mean().rename('raw').reset_index()
sp = pd.read_csv(D / 'ROIs_all_splines.csv', index_col=0)
sp = sp[sp.Time <= 1 + 1e-9]
sp['se'] = (sp.upper_ci - sp.lower_ci) / (2 * 1.959964)
a = sp.merge(raw, on=['ROIs', 'Memory_Stage', 'Time'], validate='1:1')
a['sel'] = ((a.lower_ci_simul > 0) | (a.upper_ci_simul < 0)) & (np.sign(a.raw) == np.sign(a.predicted_gc))
a = a.sort_values(['Memory_Stage', 'ROIs', 'Time']).reset_index(drop=True)
new_run = (~a.sel.shift(fill_value=False)) | (a.ROIs != a.ROIs.shift()) | (a.Memory_Stage != a.Memory_Stage.shift()) | \
          (a.Time.diff() > 0.03125 * 1.5)
rid = (new_run & a.sel).cumsum().where(a.sel)
a['sel'] = a.sel & (rid.map(rid.value_counts()) >= MR)
k = trim_arrow_edge_peaks(a[a.sel], ['Memory_Stage', 'ROIs'], 'predicted_gc', 'se', 0.0, 1.0, min_run=MR)
for st in ['New', 'Recent', 'Old']:
    region_z(k[k.Memory_Stage == st], 'predicted_gc', 'se').to_csv(T / f'{PFX}_{st.lower()}_region_netflow_stats.csv', index=False)

# ---- contrast panels ----
c = pd.read_csv(CELLS)
for name, tag in [('New - Recent', 'new_minus_recent'), ('New - Old', 'new_minus_old')]:
    x = c[c.contrast == name]
    r = region_z(x, 'Estimate', 'SE')
    r.to_csv(T / f'{PFX}_{tag}_region_netflow_stats.csv', index=False)
    print(f'{BAND} {name}: {x.ROIs.nunique()} connections, {r.region.nunique()} regions')
