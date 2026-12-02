"""Subject-level grand-average statistics from the raw data (ROIs_all_data_used.csv).

1. Per subject x ROI pair x stage x time: weights-weighted mean of gc_values over that
   subject's Glasser pairs.
2. Across subjects (equal weight per subject): mean, SE, t = mean/SE, two-sided p (df = n-1).
3. Contrasts: paired per-subject stage differences, then the same t-test.
FDR (Benjamini-Hochberg) is applied within each panel across all ROI pairs x time points.
Time points restricted to t <= 1 to match the spline outputs.

usage: python raw_stats.py <data_dir> <out_dir>
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

data_dir, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
d = pd.read_csv(data_dir / 'ROIs_all_data_used.csv', index_col=0)
d = d[d.Time <= 1 + 1e-9]

d['wg'] = d.gc_values * d.weights
k = ['ROIs', 'Memory_Stage', 'Time', 'subjID']
s = d.groupby(k)[['wg', 'weights']].sum()
subj = (s.wg / s.weights).rename('gc').reset_index()


def ttab(df, panel_col):
    g = df.groupby([panel_col, 'ROIs', 'Time']).gc
    out = g.agg(mean='mean', sd='std', n='count').reset_index()
    out['se'] = out.sd / np.sqrt(out.n)
    out['t'] = out['mean'] / out.se
    out['p'] = 2 * stats.t.sf(out.t.abs(), out.n - 1)
    out.loc[out.se == 0, ['t', 'p']] = [0.0, 1.0]
    out['q'] = np.nan
    for _, idx in out.groupby(panel_col).groups.items():
        out.loc[idx, 'q'] = stats.false_discovery_control(out.loc[idx, 'p'].fillna(1).values)
    return out.rename(columns={panel_col: 'panel'})


stages = ttab(subj, 'Memory_Stage')

w = subj.pivot_table(index=['ROIs', 'Time', 'subjID'], columns='Memory_Stage', values='gc')
cons = []
for a, b in [('New', 'Old'), ('New', 'Recent'), ('Old', 'Recent')]:
    x = (w[a] - w[b]).rename('gc').reset_index()
    x['Contrast'] = f'{a} - {b}'
    cons.append(x)
contrasts = ttab(pd.concat(cons), 'Contrast')

out_dir.mkdir(exist_ok=True, parents=True)
stages.to_csv(out_dir / 'raw_stage_stats.csv', index=False)
contrasts.to_csv(out_dir / 'raw_contrast_stats.csv', index=False)
for name, t in [('stages', stages), ('contrasts', contrasts)]:
    per = t.groupby(['panel', 'Time']).agg(p05=('p', lambda x: (x < .05).sum()), fdr=('q', lambda x: (x < .05).sum()))
    print(name, 'arrows/frame  p<.05: mean %.1f max %d | FDR<.05: mean %.1f max %d' %
          (per.p05.mean(), per.p05.max(), per.fdr.mean(), per.fdr.max()))
    print('   |t| quantiles (p<.05 cells):', t.loc[t.p < .05, 't'].abs().quantile([.5, .9, .98, 1]).round(1).tolist())
