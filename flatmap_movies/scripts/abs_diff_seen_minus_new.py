"""Mean over time of |seen before| − |New| per connection, from the subject-level raw data.

Per patient, connection and time point: net GC per stage = weighted mean over the connection's Glasser pairs;
seen before = (Old + Recent)/2; diff = |seen before| − |New|. Per connection: mean of diff over time points (0–1 s),
then mean across patients. Band summary: mean over connections; test across patients (each patient's diff averaged
over its connections and time) and across connections (Wilcoxon signed-rank on per-connection means).

usage: python abs_diff_seen_minus_new.py <out.csv> Delta=<data_dir>[::<cells.csv>] Theta=... Alpha=...
Writes <out.csv> (per connection) and <out>_summary.csv.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

out = Path(sys.argv[1]); rows, summ = [], []
for arg in sys.argv[2:]:
    b, D = arg.split('=', 1); pairs = None
    if '::' in D: D, f = D.split('::'); pairs = set(pd.read_csv(f).ROIs)
    d = pd.read_csv(Path(D) / 'ROIs_all_data_used.csv', usecols=['subjID', 'Time', 'Memory_Stage', 'ROIs', 'gc_values', 'weights'])
    d = d[d.Time <= 1 + 1e-9]
    if pairs is not None: d = d[d.ROIs.isin(pairs)]
    d['wg'] = d.gc_values * d.weights
    s = d.groupby(['subjID', 'ROIs', 'Time', 'Memory_Stage'])[['wg', 'weights']].sum()
    w = (s.wg / s.weights).unstack('Memory_Stage')
    diff = (((w['Old'] + w['Recent']) / 2).abs() - w['New'].abs()).dropna().rename('diff')
    pc = diff.groupby(['subjID', 'ROIs']).mean()                       # time-averaged per patient × connection
    con = pc.groupby('ROIs').agg(mean_diff='mean', sem='sem', n_patients='count')
    con['p_patients'] = [stats.ttest_1samp(pc.xs(r, level='ROIs'), 0).pvalue if n >= 3 else np.nan
                         for r, n in con.n_patients.items()]
    con.insert(0, 'band', b); rows.append(con.reset_index())
    subj = diff.groupby('subjID').mean()                                # per patient: over connections and time
    tp, wp = stats.ttest_1samp(subj, 0), stats.wilcoxon(con.mean_diff)
    tc = diff.groupby(['subjID', 'Time']).mean().groupby('Time').mean()  # brain-wide time course
    summ.append(dict(band=b, n_connections=len(con), mean_diff_over_connections=con.mean_diff.mean(),
                     median=con.mean_diff.median(), n_seen_larger=int((con.mean_diff > 0).sum()),
                     n_new_larger=int((con.mean_diff < 0).sum()),
                     patient_mean=subj.mean(), patient_sem=subj.sem(), t_patients=tp.statistic, p_patients=tp.pvalue,
                     p_wilcoxon_connections=wp.pvalue,
                     mean_abs_new=w['New'].abs().mean(), mean_abs_seen=((w['Old'] + w['Recent']) / 2).abs().mean(),
                     timecourse_min=tc.min(), timecourse_max=tc.max(), n_timepoints_seen_larger=int((tc > 0).sum()), n_timepoints=len(tc)))
pd.concat(rows).to_csv(out, index=False)
sm = pd.DataFrame(summ); sm.to_csv(out.with_name(out.stem + '_summary.csv'), index=False)
pd.set_option('display.width', 250); print(sm.T.to_string())
