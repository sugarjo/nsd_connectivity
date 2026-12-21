# Granger-causality flatmap movies

Arrows between broad ROIs on a left-hemisphere flatmap (HCP S1200 fs_LR 32k flat surface, Glasser
MMP1.0 parcels grouped into the 33 ROIs of the analysis). Data are pooled across hemispheres.
Values are signed net GC: for an ROI pair `A-B`, positive = net A→B, negative = net B→A.

## Movies (`movies/`)

| File | Content |
|---|---|
| `gc_hybrid_qc_netflow.mp4` | Condition-specific: three panels, New – Recent – Old |
| `gc_pooled_spline_netflow_spline_indep.mp4` | Pooled movie with the same arrow selection, but arrows from the pooled spline's z = estimate/SE and region colours = spline z of the region's mean signed estimate, SE assuming independent connections (caps of 6) |
| `region_timeline_pooled_peak_spline_indep.png` | Peak-ordered region × time plot for the pooled spline-valued movie (independence z) |
| `gc_hybrid_qc_netflow_spline_indep.mp4` | Condition-specific movie (New – Recent – Old) with the same arrow selection, but arrows from spline z = estimate/SE and region colours = spline z of the region's mean signed estimate, SE assuming independent connections (caps of 6) |
| `gc_pooled_spline_netflow.mp4` | Stage-independent: one panel, stages combined |
| `gc_new_vs_seen_before_3panel.mp4` | Three panels: New \| seen before = (Old + Recent)/2 \| New − seen before. Same hybrid rules in every panel; in all panels, significance windows whose peak \|estimate/SE\| is at t = 0 or t = 1.0 (last predicted time point) are trimmed from that edge up to the first trough of \|estimate/SE\| (the rest is kept if ≥3 time points; windows declining throughout are removed whole); contrast time points removed this way are also removed from the New and seen-before panels at the same connection × time points (other windows of those connections are kept). Grey arrows in the New and seen-before panels: connections in the contrast panel at that time that are not significant in that condition (direction/width from its raw t); region colours use only the black (significant) arrows |
| `region_timeline_new_vs_seen_before.png` | Region × time for the three-panel movie (New \| seen before \| New − seen before), shared rows ordered by the contrast panel (sign at peak, then peak time); order in `region_timeline_new_vs_seen_before.csv` |
| `gc_recent_vs_old_3panel.mp4` | Three panels: Recent \| Old \| Recent − Old, same rules as the New vs seen-before movie. Contrast = the model's Old − Recent contrast with its sign flipped (SE and simultaneous band taken directly from the contrast file) |
| `region_timeline_recent_vs_old.png` | Region × time for the Recent vs Old movie, rows ordered by the contrast panel |
| `gc_new_vs_seen_before_3panel_spline.mp4`, `region_timeline_new_vs_seen_before_spline.png`; `..._spline_indep` | New vs seen before with spline-valued arrows and region colours (mean z; or z assuming independence), as for Recent vs Old below. Seen-before SEs are approximate (stage SEs from pointwise CIs) |
| `region_timeline_new_vs_seen_before_raw_sharedorder.png`, `region_timeline_new_vs_seen_before_spline_indep_sharedorder.png` | Raw-t and spline-independence region plots for New vs seen before with identical rows and row order (taken from the spline-independence version), for side-by-side comparison |
| `region_timeline_new_vs_seen_before_spline_indep_contrast_only.png`, `region_timeline_recent_vs_old_spline_indep_contrast_only.png` | Independence-z region plots without the regions that have no significant contrast |
| `gc_recent_vs_old_3panel_spline_indep_abs_dom.mp4` | As the absolute-difference movie, but each contrast arrow takes its direction and colour from whichever condition (Recent = teal, Old = orange) has the larger \|spline z\| on that connection at that time; width = size of the difference |
| `gc_recent_vs_old_3panel_spline_indep_abs.mp4` | As the Recent vs Old spline-independence movie, but the contrast panel colours regions by the size of the difference (\|Recent − Old\|, purple colour map); arrows unchanged |
| `gc_recent_vs_old_3panel_spline.mp4`, `region_timeline_recent_vs_old_spline.png` | Same selection as the Recent vs Old figures (incl. the raw-data sign rule), but arrow direction/width = spline z (estimate/SE, capped at 6) and region colour = mean signed spline z of the region's arrowed connections (descriptive; capped at ±6) |
| `gc_recent_vs_old_3panel_spline_indep.mp4`, `region_timeline_recent_vs_old_spline_indep.png` | As the spline version, but region colour = z of the region's mean signed spline estimate, with SE = √(Σ SE²)/k assuming the k connection splines are independent (likely overconfident if connections are positively correlated) |
| `gc_new_vs_familiar_netflow.mp4` | Contrast New − (Old + Recent)/2: one panel; arrow A→B = net A→B GC larger for new images |
| `gc_new_vs_familiar_direction.mp4` | Same connections, drawn in the familiar flow direction: red = strengthened for New, blue = weakened, grey dashed = familiar direction unclear (\|t\| < 1). Region glyph: left = output change, right = input change |
| `region_timeline_new_vs_familiar_direction.png` | Region × time: output change (as familiar sender) and input change (as familiar receiver) for New vs familiar |
| `region_timeline_pooled.png` | Region × time plot of net sender (red) / receiver (blue) for the pooled result; rows ordered by initial role, then onset (`region_timeline_pooled.csv` gives the order) |
| `region_timeline_pooled_peak.png` | Same, rows ordered by role at each region's peak (largest \|t\|), then peak time (`region_timeline_pooled_peak.csv`) |

Both movies cover t = 0–1 (33 time points, the range of the spline predictions), at 4 fps. A `.png`
still of the middle frame sits next to each movie.

### Raw-data quantities (both movies)

- **Subject-level GC:** the `weights`-weighted mean of `gc_values` over the subject's Glasser
  pairs, per ROI pair × stage × time.
- **Arrow direction and width:** t = mean / SE across subjects, with SE = SD / √n. Width is linear
  in |t|, capped at 10.
- **Region colour:** per subject, the mean signed GC over the region's *arrowed* connections
  (outgoing +, incoming −), then t across subjects. Red = net output, blue = net input, capped at
  ±5. Regions with no arrows in a frame are grey.
- **Region colour, duration rule:** a region's colour must keep the same sign for ≥3 consecutive
  time points. Shorter same-sign stretches are shown grey (e.g. a single positive time point before a
  long negative stretch).
- **Region colour, edge-peak rule (three-panel, pooled and condition-specific outputs):** in every
  panel, a region's same-sign window whose peak |t| is at t = 0 or t = 1.0 is trimmed from that edge
  up to the first trough of |t|; the rest is kept if still ≥3 time points.
- **Arrow anchors:** the point of each region furthest from all of its borders. Amygdala and
  hippocampus are shown in a separate "subcortical" box.

### Which arrows are shown

**Condition-specific movie (`gc_hybrid_qc_netflow.mp4`):**
1. The stage's spline simultaneous band (`lower_ci_simul`/`upper_ci_simul`) excludes 0.
2. The spline sign agrees with the raw grand-mean sign at that time point.
3. The remaining time points form a run of ≥3 consecutive time points (~94 ms).
4. Edge peaks: a window whose peak |estimate/SE| is at t = 0 or t = 1.0 is trimmed from that edge up to
   the first trough of |estimate/SE|; the rest is kept if still ≥3 time points (stage SE from the
   pointwise CI).

**Pooled movie (`gc_pooled_spline_netflow.mp4`):**
- The data are each subject's GC averaged over the three stages.
- Arrows come from a pooled spline: the mean of the three stage curves.
- Its SE combines the stage variances with the covariances between stages. The covariances are
  recovered from the contrast SEs, using SE(A−B)² = Var A + Var B − 2 Cov(A, B).
- The simultaneous band uses the largest of the three stages' critical values (conservative).
- The same sign rule, ≥3-consecutive-time-point rule and edge-peak trimming as above are then applied
  (pooled SE for |estimate/SE|).

**Approximations in the pooled spline:**
- Stage SEs are taken from the pointwise CIs, which are slightly asymmetric (~1%).
- The critical value is borrowed from the stage curves, not recomputed for the pooled curve.
- An exact version needs the fitted models: average the prediction matrices, then simulate from
  the posterior.

### New dataset (`nsd_connectivity.7z` on main)

| File | Content |
|---|---|
| `movies/sampled_areas_nsd_connectivity.png` | Flatmap of the 34 sampled ROIs in the new dataset (one colour per ROI, unsampled parcels grey), with parcels, subjects and connections per ROI (`.csv` alongside). For display only, unsampled bridge parcels are coloured with their ROI so it forms one continuous area: V3 (EVC), 55b (PreM), VMV2 and VMV3 (IT), V4t (MT+); marked with * and not used in any analysis |
| `movies/sampled_areas_nsd_connectivity_subjects.svg` | Same map as SVG, each ROI labelled with its number of subjects (stand-in until per-area electrode counts are available); S1_S2 shown as S1. Surface rasterised, text editable |
| `movies/sampled_areas_nsd_connectivity_subjects_colour.svg` | Same map (SVG), ROIs coloured by number of subjects (sequential blue scale, 3–14); labels show ROI names only |

**`nsd_connectivity/`:** `movies/gc_pooled_spline_netflow_spline_indep.mp4` and its tables are the pooled spline
movie (spline z, independence region z) on the new data. Sign convention (confirmed): positive `gc_values` for `A-B`
means A→B. For the same `A-B` labels the old `ROIs_all_splines.7z` data have the opposite sign (r = −0.95), so arrow
directions and sender/receiver roles in all figures made from the old data are reversed relative to the new data.

`movies/gc_pooled_spline_frames.svg`: five frames of that movie (125, 219, 312, 406, 500 ms), the smallest evenly spaced set of time points in which every one of its 43 connections appears at least once; made with `scripts/pooled_frames_svg.py`.

`movies/region_timeline_pooled_peak_spline_indep.svg`/`.png`: region × time plot for that movie (uncorrected; same inclusion rules), rows ordered by role at peak, then peak time.

`movies/region_timeline_new_vs_seen_before_spline_indep.svg`/`.png` (and the movie `gc_new_vs_seen_before_3panel_spline_indep.mp4`): New | seen before | New − seen before on the new data, spline z with independent SEs, same rules as the three-panel figures (no correction across connections); rows ordered by the contrast panel.

`movies/gc_new_minus_seen_before_dominant.mp4` (`scripts/contrast_dominant_movie.py`): the New − seen before contrast arrows only; direction and colour from the condition with the larger |spline z| (teal = New, orange = seen before), dotted where New and seen before flow in opposite directions, width = |difference|; regions coloured by |difference| (purple). Per-arrow details: `tables/contrast_dominant_new_minus_seen_cells.csv`.

`movies/gc_recent_minus_old_dominant.mp4`: the same for Recent − Old (teal = Recent, orange = Old; 4th argument `recent_vs_old`).

`movies/gc_recent_minus_old_dominant_frames.svg`: 8 frames of the Recent − Old movie (31, 156, 250, 375, 500, 656, 750, 906 ms), the minimum set showing all 62 contrast connections (5th argument `recent_vs_old`).

`movies/gc_new_minus_seen_before_dominant_frames.svg` (`scripts/contrast_dominant_frames_svg.py`): 8 frames of that movie (94, 188, 250, 375, 469, 625, 750, 906 ms), the minimum set in which all 76 contrast connections appear at least once.

`movies/region_timeline_recent_vs_old_spline_indep.svg`/`.png` (and movie `gc_recent_vs_old_3panel_spline_indep.mp4`): Recent | Old | Recent − Old on the new data, spline z with independent SEs, same rules, no correction across connections; rows ordered by the contrast panel.

**Continuous areas:** the pooled spline movies for Delta, Theta and Alpha are drawn with `FLATMAP_FILL=1`, which applies the same display-only fill as the coverage map (V3 → EVC, 55b → PreM, VMV2/VMV3 → IT, V4t → MT+), so these ROIs appear as one continuous area and their arrow anchors move accordingly. The fill does not affect any analysis.

**Band figures:** `movies/gc_pooled_frames_delta.svg`, `Theta/movies/gc_pooled_frames_theta.svg`, `Alpha/movies/gc_pooled_frames_alpha.svg` show the same 5 evenly spaced time points (94, 219, 344, 469, 594 ms; 125 ms apart) for each band, with continuous areas. Among evenly spaced sets, this one shows a high share of each band's connections across the widest time range: Delta 93%, Theta 94%, Alpha 100%.

**Band region plots:** `movies/region_timeline_pooled_peak_delta.svg`, `Theta/movies/region_timeline_pooled_peak_theta.svg`, `Alpha/movies/region_timeline_pooled_peak_alpha.svg` (+ `.png`, `.csv`): peak-ordered region × time plots of the pooled spline result (spline z, independence), showing only regions with at least one significant connection (Delta 29, Theta 29, Alpha 21 of 34).

**Band contrast movies:** `movies/gc_new_minus_seen_before_dominant.mp4` (Delta), `Theta/movies/…` and `Alpha/movies/…`: New − seen before with dominant-condition arrows, continuous areas, band in the title. Theta and Alpha contrast tables were built with `new_vs_familiar.py` and `three_panel_movie.py … new_vs_seen spline_indep` as for Delta.

**Band contrast region plots:** `movies/region_timeline_new_vs_seen_before_delta_contrast_only.svg`, `Theta/movies/…_theta_contrast_only.svg`, `Alpha/movies/…_alpha_contrast_only.svg` (+ `.png`, `.csv`): New | seen before | New − seen before region × time (spline z, independence), only regions with a significant contrast (Delta 33, Theta 32, Alpha 28 of 34); rows ordered by the contrast.

**Band contrast figures:** `movies/gc_new_minus_seen_before_frames_delta.svg`, `Theta/movies/…_theta.svg`, `Alpha/movies/…_alpha.svg`: New − seen before (dominant-condition arrows) at the same 5 evenly spaced time points (62, 250, 438, 625, 812 ms; ~188 ms apart), the evenly spaced set showing the most contrast connections: Delta 88%, Theta 81%, Alpha 80%.

**Within day vs Between days figures:** `movies/gc_within_minus_between_days_frames_delta.svg`, `Theta/movies/…_theta.svg`, `Alpha/movies/…_alpha.svg`: the Recent − Old contrast, labelled Within day (= Recent) and Between days (= Old), at the same 5 time points as the New − seen before figures (62, 250, 438, 625, 812 ms). Contrast connections shown: Delta 54/62, Theta 40/56, Alpha 23/40. Theta and Alpha Recent − Old tables built with `three_panel_movie.py … recent_vs_old spline_indep`.

**Within day vs Between days movies:** `movies/gc_within_minus_between_days_dominant.mp4` (Delta), `Theta/movies/…`, `Alpha/movies/…`: Recent − Old labelled Within day − Between days, dominant-condition arrows, continuous areas, band in the title (`contrast_dominant_movie.py … recent_vs_old <band> "labels=Within day,Between days"`).

**Within day vs Between days region plots:** `movies/region_timeline_within_vs_between_days_delta_contrast_only.svg`, `Theta/movies/…_theta_contrast_only.svg`, `Alpha/movies/…_alpha_contrast_only.svg` (+ `.png`, `.csv`): Within day | Between days | Within day − Between days (spline z, independence), only regions with a significant contrast (Delta 33, Theta 31, Alpha 32 of 34).

**Bonferroni ×3 across contrasts (`*_bonf3` outputs):** New − seen before and Within day − Between days movies per band
with contrast p-values multiplied by 3 (`three_panel_movie.py … spline_indep bonf3`, `contrast_dominant_movie.py … bonf3`).
Implemented as a stricter simultaneous critical value: from each connection's critical value c (α = .05), an effective
number of independent time points N is derived (1 − (1 − p(c))^N = .05) and the critical value for family-wise α = .05/3
over N is used (median ≈ 2.7–2.8 → 3.0–3.15). The other rules are unchanged.

**Bonferroni ×3 5-panel figures:** `gc_new_minus_seen_before_frames_<band>_bonf3.svg` and `gc_within_minus_between_days_frames_<band>_bonf3.svg` (in each band's `movies/`): the corrected contrasts at 125, 281, 438, 594, 750 ms (156 ms apart), the evenly spaced set covering the most corrected connections across all six figures (162 of 200).

**Single-connection splines:** `movies/spline_AMYG-EVC_within_vs_between_days.svg`/`.png` (`scripts/plot_connection_splines.py`): AMYG→EVC Within day and Between days splines (pointwise CI shaded, simultaneous band dashed) and their contrast with uncorrected and p × 3 bands, for Delta, Theta and Alpha.

**Plus across-region FDR (`*_bonf3_fdranova` outputs):** as the Bonferroni ×3 contrast movies, but contrast arrows are only kept for connections whose `FDR_anova.p` (stage-effect omnibus test, FDR-corrected as supplied in the contrast tables; one value per connection, the same for all contrasts and time points) is < .05 (`three_panel_movie.py … bonf3 fdranova`, `contrast_dominant_movie.py … bonf3 fdranova`). Connections passing: Delta 124, Theta 90, Alpha 98.

**p × 3 + FDR anova 5-panel figures:** `gc_new_minus_seen_before_frames_<band>_bonf3_fdranova.svg` and `gc_within_minus_between_days_frames_<band>_bonf3_fdranova.svg`: at 156, 312, 469, 625, 781 ms (156 ms apart), chosen as the evenly spaced set covering most of the 166 corrected connections (130) while keeping every figure at ≥69% coverage and avoiding the first 100 ms.

**p × 3 + FDR anova region plots:** `region_timeline_new_vs_seen_before_<band>_bonf3_fdranova` and `region_timeline_within_vs_between_days_<band>_bonf3_fdranova` (`.svg`, `.png`, `.csv`, in each band's `movies/`): three-panel region × time plots from the fully corrected contrasts, only regions with a significant contrast.

**Frequency bands:** everything directly in `nsd_connectivity/` is the **Delta (2–4 Hz)** band (`nsd_connectivity.7z`).
`nsd_connectivity/Alpha/` holds the pooled spline movie for Alpha (`Alpha.7z`). Alpha's raw data are on two offset
40-point grids (~25 ms); for the raw sign rule each subject × Glasser-pair series is linearly interpolated onto the
33-point spline grid (edge values held at 0 and 1 s). `nsd_connectivity/Theta/` holds the same for Theta (`Theta.7z`, updated file set; contrasts match the splines).

**Correction across connections (`*_fdr` outputs, `tables_fdr/`):** the simultaneous band only corrects across time
within a connection. For each connection, an effective number of independent time points is recovered from its
simultaneous critical value c (1 − (1 − p(c))^N_eff = 0.05); its global p-value is 1 − (1 − p_min)^N_eff, with p_min
from the largest |spline z|. Benjamini–Hochberg FDR across the 361 connections (q < .05) keeps 9 connections
(Bonferroni: 3); within them, time points with |z| above the critical value at the FDR-implied per-connection α
(median 3.93 vs 2.85) are kept, then the usual sign, ≥3-time-point and edge rules apply → 6 connections.
Global p-values: `tables/pooled_spline_global_p.csv`. `movies/gc_pooled_spline_frames_fdr.svg` shows the 2 frames
(219, 406 ms) that together contain all 6.

`scripts/glasser_to_region_nsd_connectivity.csv` maps Glasser parcels to the new ROIs (inferred from `ROIs`/`G1`/`G2`;
`R1`/`R2` are again swapped in ~20% of rows). `flatmap.py` uses it when `FLATMAP_G2R` points to it:

```bash
FLATMAP_G2R=flatmap_movies/scripts/glasser_to_region_nsd_connectivity.csv \
  python3 flatmap_movies/scripts/sampled_areas_map.py <bp_rem_ROIs_all_data_used.csv> flatmap_movies/movies/sampled_areas_nsd_connectivity.png
```

## Tables (`tables/`)

| File | Content |
|---|---|
| `hybrid_qc_selected_cells.csv` | Arrows in the condition-specific movie (stage, pair, time, spline GC, raw mean, t, n) |
| `hybrid_region_netflow_stats.csv` | Region colours in the condition-specific movie |
| `pooled_spline.csv` | Pooled spline, SE, pointwise CI and simultaneous bands (both critical-value versions) |
| `pooled_spline_selected_cells.csv` | Arrows in the pooled movie |
| `pooled_region_netflow_stats.csv` | Region colours in the pooled movie |

`raw_stage_stats.csv`, `raw_contrast_stats.csv` and `raw_region_netflow_stats.csv` are large
intermediates. They aren't committed; `run_all.sh` regenerates them.

## Reproduce

```bash
pip install hcp-utils nibabel nilearn matplotlib scipy pandas py7zr   # also needs ffmpeg
bash flatmap_movies/run_all.sh            # extracts ROIs_all_splines.7z to flatmap_movies/data/
```

## Scripts (`scripts/`)

| Script | Role |
|---|---|
| `flatmap.py` | Flatmap geometry, Glasser labels and region anchors |
| `glasser_to_region.csv` | Which Glasser parcels form each ROI, inferred from `ROIs_all_data_used.csv` |
| `make_movie_helpers.py` | Region abbreviations; parses `A-B` pair labels |
| `raw_stats.py` | Subject-level t statistics from the raw data |
| `pooled_spline.py` | Pooled spline and its bands |
| `new_vs_familiar.py` | Merged contrast New − (Old+Recent)/2 = mean of New−Old and New−Recent; SE exact from the contrast SEs, Cov = (SE²(N−O) + SE²(N−R) − SE²(O−R))/2; simultaneous band with the larger of the two contrasts' critical values |
| `region_timeline_3panel.py` | Region × time plot for a three-panel movie (3rd argument `new_vs_seen` or `recent_vs_old`; optional 4th argument `raw`, `spline` or `spline_indep`; optional `contrast_only` to leave out regions without a significant contrast) |
| `three_panel_movie.py` | Three-panel movies (4th argument `new_vs_seen` or `recent_vs_old`; optional 5th argument `spline` or `spline_indep` to display spline values instead of raw t; optional `abs_contrast` to colour the contrast panel by |difference|, `dominant_arrows` to orient/colour contrast arrows by the condition with the larger |value|). The seen-before spline is the mean of the Old and Recent curves, with Var = (Var_O + Var_R + 2 Cov_OR)/4 and Cov_OR from the Old−Recent contrast SE (stage SEs approximate, as for the pooled spline) |
| `new_vs_familiar_direction.py` | Strengthened / weakened split and per-region output / input change (movie + region × time plot) |
| `make_netflow_movie.py` | Condition-specific movie (modes `raw`, `hybrid`, `hybrid_qc`; optional 5th argument `spline` or `spline_indep` for spline display values) |
| `make_pooled_movie.py` | Single-panel movies: `pooled_spline`, `new_vs_familiar` (raw: per subject New − (Old+Recent)/2), default `any_stage`; optional 5th argument `spline` or `spline_indep` (pooled_spline only) |
| `region_timeline.py` | Region × time sender/receiver plot from the pooled tables (`onset`/`peak` order; optional `spline` or `spline_indep` values) |

### Strengthened / weakened (New vs familiar)

GC values are net per pair, so a New − familiar difference alone can't say whether A→B got
stronger or B→A got weaker. Using the familiar (Old+Recent)/2 direction as reference:
- per subject d = (New − familiar) × sign(familiar group mean); d > 0 = familiar flow strengthened
  for New, d < 0 = weakened.
- A region's **output change** is the mean d over connections where it is the familiar sender.
  Its **input change** is the mean d over connections where it is the familiar receiver. Each is
  turned into a t across subjects.
- Connections whose familiar flow is unclear (|t_fam| < 1) are left unclassified. This is about
  half of the selected time points.
- This still works with net flow only. Separating true one-way changes would need the
  unidirectional GC values (A→B and B→A).

## Note on the input data

In `ROIs_all_data_used.csv`, `R1`/`R2` are swapped relative to `ROIs`/`G1`/`G2` in 737 of the
3,219 Glasser pairs. These scripts use `ROIs`, `G1` and `G2`, which are consistent with each other,
and ignore `R1`/`R2`.

**Driver-split region plot:** `movies/region_timeline_new_vs_seen_before_delta_bonf3_fdranova_split.svg`/`.png`/`.csv` (`region_timeline_3panel.py … split_driver`): as the corrected Delta New vs seen before region plot, but each contrast group is split (dashed line) by what drives the region's peak contrast, judged from the condition panels over the region's peak run (summed positive region z of the condition with more output vs summed negative region z of the other condition; the dominant-condition contrast arrows, weighted by |contrast z|, decide only when both panels are empty there): more output for New / more input for seen before (top), more output for seen before / more input for New (bottom); then peak time. The `.csv` lists the panel weights (`p_out`, `p_in`), arrow weights (`w_out`, `w_in`) and which was used (`basis`).

**Contrast count time course:** `movies/contrast_count_new_vs_seen_before_delta_bonf3_fdranova.svg`/`.png`/`.csv` (`scripts/contrast_count_timecourse.py <tables> <out> new_vs_seen bonf3 fdranova`): number of significant New − seen before connections per time point (p × 3, FDR anova), split by the condition with the larger |spline z| (teal = New, orange = seen before), with the total dashed. Same for Theta and Alpha (`Theta/movies/…_theta…`, `Alpha/movies/…_alpha…`); all three share a y-axis of 0–15 (`ymax=15`).

**Onset contrast splines:** `movies/splines_new_vs_seen_before_onset_connections_delta.svg`/`.png` (`scripts/plot_nvs_contrast_splines.py <data_dir> <tables> <out> 3 ACC-IPS ACC-TPOJ ACC-pIC HP-paraIC fdranova`): New and seen-before splines (top) and the New − seen before contrast (bottom; pointwise CI, simultaneous band, p × 3 band, corrected significant points) for the four Delta contrast connections significant at t = 0.

**Edge rule on the estimate (`EDGE_ON=est`):** setting the environment variable `EDGE_ON=est` makes the edge-peak rule (arrows; `three_panel_movie.py` and `make_movie_helpers.trim_arrow_edge_peaks`) judge the peak and trough on |estimate| instead of |estimate/SE|. All contrast outputs (New vs seen before, Within day vs Between days; all bands, all correction levels: tables, movies, frame SVGs, region plots, count plots) were regenerated with `EDGE_ON=est`. The pooled spline movies for all three bands (with their 5-frame SVGs and peak-ordered region plots) were also regenerated with `EDGE_ON=est`: Delta 44 → 43 connections (EC-PCC removed; ACC-DLPFC trimmed to 0–406 ms), Theta 52 → 49 (AMYG-pIC, PreM-DLPFC, pIC-STC removed), Alpha 29 → 25 (HP-TP, PCC-PHA, TE2-TP, pOP-STC removed). The condition-specific movies (`make_netflow_movie.py`) and the FDR-gated pooled movie (`*_fdr`) still use the default |z| rule.

**Contrast restricted to the pooled connections (`*_onlypooled`):** `contrast_dominant_movie.py … only_pairs=nsd_connectivity/tables/pooled_spline_spline_indep_selected_cells.csv` keeps only contrast arrows for connections that appear in the pooled (all conditions) movie; region colours are recomputed from those arrows. Delta New vs seen before: `movies/gc_new_minus_seen_before_dominant_bonf3_fdranova_onlypooled.mp4` (p × 3 + FDR anova: 5 of 43 connections — ACC-DLPFC, ACC-pIC, ANG-PCC, ANG-TP, PreM-STC) and `movies/gc_new_minus_seen_before_dominant_onlypooled.mp4` (uncorrected: 9 of 69).

**ACC and HP contrast splines:** `movies/splines_new_vs_seen_before_ACC_delta.svg`/`.png` (ACC-IPS, ACC-pIC, ACC-DLPFC, EC-ACC, S1_S2-ACC, AMYG-ACC) and `movies/splines_new_vs_seen_before_HP_delta.svg`/`.png` (HP-paraIC, HP-aSMG, HP-ANG, HP-pIC, HP-IPS): all Delta New vs seen before connections involving ACC or HP that are significant after p × 3 + FDR anova (same layout as the onset contrast splines; panels ordered by onset of significance).

**Pooled connection counts over time:** `movies/pooled_count_all_bands.svg`/`.png`/`.csv` (`scripts/pooled_count_timecourse.py <out> Delta=nsd_connectivity/tables Theta=nsd_connectivity/Theta/tables Alpha=nsd_connectivity/Alpha/tables`): number of connections per time point whose pooled (all conditions) net GC differs from 0, as in the pooled spline movies (estimate-based edge rule). Peaks: Delta 26 at 344 ms, Theta 25 at 344 ms, Alpha 17 at 219 ms.

**Band-specific minimum run length (`MIN_RUN`), current outputs:** a connection (arrow) now needs at least `MIN_RUN` consecutive significant time points (environment variable `MIN_RUN`, default 3; also applies to what remains after edge-peak trimming): **Delta 4, Theta 2, Alpha 1** (no run requirement). All contrast outputs (both contrasts, all correction levels: tables, movies, 5-panel figures, region plots, count plots), the pooled spline movies, their frame figures and region plots, the `_onlypooled` movies and `pooled_count_all_bands` were regenerated this way (with `EDGE_ON=est`); counts quoted earlier in this README refer to the previous uniform rule of 3. Region colours still require same-sign runs of ≥ 3 time points. New counts (connections): New vs seen before, p × 3 + FDR anova — Delta 43 → 36, Theta 27 → 39, Alpha 13 → 31; pooled — Delta 43 → 36, Theta 49 → 54, Alpha 25 → 41.

**Raw-data checks (New vs seen before):**
- `movies/brainwide_abs_connectivity_new_vs_seen.svg`/`.png`/`.csv` (`scripts/brainwide_abs_connectivity.py <out> Delta=<data> Theta=<data> Alpha=<data>`): per patient, |net GC| per connection (weighted mean over Glasser pairs; seen before = (Old + Recent)/2) averaged over all of the patient's connections; mean ± SEM across the 16 patients for each band, and the paired difference |New| − |seen before| with a t-test across patients per time point (BH-FDR across time).
- `movies/raw_contrast_count_new_vs_seen.svg`/`.png`/`.csv` (`scripts/raw_contrast_count.py`, same arguments): raw analogue of the contrast count plot — per time point, connections whose paired difference New − seen before is p < .05 (t-test across patients, ≥ 3 patients, uncorrected), split by the condition with the larger |mean|, with the number expected by chance.
- `_sigconn` versions of both (`movies/brainwide_abs_connectivity_new_vs_seen_sigconn.*`, `movies/raw_contrast_count_new_vs_seen_sigconn.*`): restricted to each band's significant New vs seen before connections (p × 3 + FDR anova; argument form `Band=<data_dir>::<tables>/contrast_dominant_new_minus_seen_bonf3_fdranova_cells.csv`). Note: these connections were selected for a New vs seen before difference, so any difference here is not independent evidence.

**Mean |seen before| − |New| per connection:** `movies/abs_diff_seen_minus_new.csv` (+ `_summary.csv`; `_sigconn` = only each band's significant New vs seen before connections), from `scripts/abs_diff_seen_minus_new.py <out.csv> Delta=<data>[::<cells.csv>] ...`. Per patient, connection and time point |net GC| (weighted over Glasser pairs; seen before = (Old + Recent)/2), difference |seen before| − |New| averaged over 0–1 s, then across patients. Summary: mean over connections, t-test across patients (each patient's mean over connections and time) and Wilcoxon across connections.

**Time course of |seen before| − |New|:** `movies/abs_diff_seen_minus_new_timecourse.svg`/`.png`/`.csv` (`scripts/abs_diff_timecourse.py <out.svg> Delta=<data>[::<cells.csv>] ...`): per patient the difference averaged over connections; mean ± SEM across patients per time point; top row all connections, bottom row only the significant contrast connections; one-sample t-test per time point, BH-FDR across time.

**Dotted arrows (stricter rule):** in `contrast_dominant_movie.py` an arrow is dotted only when New and seen before are both significant on their own (|spline z| > 1.96) and flow in opposite directions (previously: any sign difference). Colour and direction still come from the condition with the larger |spline z|. Re-rendered so far: `gc_new_minus_seen_before_dominant_bonf3_fdranova.mp4` for Delta/Theta/Alpha (dotted cells: Delta 3, S1_S2–EC; Theta 2, IPS–TP; Alpha 5, Aud–PreC and DLPFC–SPC). Other levels, the within- vs between-days movies and the frame SVGs still use the old rule.

**Window panels (merged time windows):** `contrast_dominant_frames_svg.py` accepts frames as windows `a-b` (s, edges included ±2 ms); every connection significant anywhere in the window is drawn once at its within-window peak, region colour = max |z| in the window. `Alpha/movies/gc_new_minus_seen_before_windows_alpha_bonf3_fdranova.svg`/`.png`: 150–281, 400–501, 780–907 ms (9, 10, 12 connections). Print version `..._127mm.svg`/`.png` (options `width_mm=127.5 used_labels`: figure 127.5 mm wide, print-size fonts/lines, only ROIs with an arrow in that panel are labelled; HP and AMYG always shown, grey and unlabelled when they have no arrow). Delta: `movies/gc_new_minus_seen_before_windows_delta_bonf3_fdranova[_127mm].svg`/`.png`, windows 187–345, 374–532, 620–785 ms (17, 13, 17 connections). Shorter Delta windows: `movies/gc_new_minus_seen_before_windows2_delta_bonf3_fdranova[_127mm].svg`/`.png`, 250–312, 406–469, 719–781 ms (14, 11, 13 connections). Single time points 281, 438, 750 ms: `movies/gc_new_minus_seen_before_frames3_delta_bonf3_fdranova[_127mm].svg`/`.png` (12, 6, 12 connections). Theta at 281, 438, 750 ms: `Theta/movies/gc_new_minus_seen_before_frames3_theta_bonf3_fdranova[_127mm].svg`/`.png` (11, 5, 5 connections; earlier version at 281, 531, 688 ms replaced).

**Within day vs Between days movies (new colours):** `{,Theta/,Alpha/}movies/gc_within_minus_between_days_dominant_bonf3_fdranova.mp4` re-rendered with the stricter dotted rule and arrow colours either side of the seen-before orange: Within day (Recent) #b8251a red, Between days (Old) #d9a10a gold (default for recent_vs_old; override with `colors=#a,#b`). Regions keep the purple scale. Arrows (cells): Delta 190 (26 connections), Theta 138, Alpha 129; dotted: Delta 1, Theta 0, Alpha 0. Count plots: `{,Theta/,Alpha/}movies/contrast_count_within_vs_between_days_<band>_bonf3_fdranova.svg`/`.png`/`.csv` and all bands in one figure `movies/contrast_count_within_vs_between_days_all_bands_bonf3_fdranova.svg`/`.png` (same red/gold colours).

**Contrast counts, all bands in one figure:** `movies/contrast_count_new_vs_seen_before_all_bands_bonf3_fdranova.svg`/`.png` (`scripts/contrast_count_all_bands.py <out> Delta=<csv> Theta=<csv> Alpha=<csv>`), three panels with a shared y-axis built from the per-band count CSVs (current band-specific run lengths).

**Significant connections per condition over time:** `movies/stage_count_new_recent_old_all_bands.svg`/`.png`/`.csv` (`scripts/stage_count_timecourse.py`): one panel per band, one line each for New (teal), Recent / within day (red) and Old / between days (gold). Per condition: the stage spline's simultaneous band excludes 0, sign agrees with the raw mean across patients, minimum run Delta 4 / Theta 2 / Alpha 1, edge rule (EDGE_ON=est); no correction across connections. Connections (peak): Delta New 33 (20 at 375 ms), Recent 45 (27 at 344 ms), Old 35 (25 at 375 ms); Theta New 58 (23 at 281 ms), Recent 63 (29 at 312 ms), Old 49 (24 at 219 ms); Alpha New 40 (20 at 250 ms), Recent 43 (17 at 188 ms), Old 43 (18 at 219 ms).

**Pairwise condition contrasts over time:** `movies/pairwise_contrast_count_all_bands_bonf3_fdranova.svg`/`.png`/`.csv` (`scripts/pairwise_contrast_count.py`), cells per band in `movies/pairwise_contrast_cells_<band>.csv`. Each of New − Old, New − Recent and Old − Recent tested with the main rules (p × 3 + FDR anova, sign agrees with the raw mean difference, minimum run Delta 4 / Theta 2 / Alpha 1, edge rule); the Old − Recent selection reproduces the Within/Between days movies exactly. Top row: each significant cell assigned to the compared condition with the larger |stage spline z|; a connection counts for a condition at a time point if it wins in at least one contrast (dashed = significant in any contrast). Bottom row: number of significant connections per contrast. Connections: Delta New 29 / Recent 30 / Old 31 (any 61); Theta 31 / 32 / 38 (65); Alpha 28 / 35 / 29 (62).

**New vs Recent and New vs Old movies:** `{,Theta/,Alpha/}movies/gc_new_minus_recent_dominant_bonf3_fdranova.mp4` and `…/gc_new_minus_old_dominant_bonf3_fdranova.mp4` (`contrast_dominant_movie.py <data> <tables> <out> pairwise <band> pair=New,Recent|New,Old cells=movies/pairwise_contrast_cells_<band>.csv bonf3 fdranova`). Same selection as the pairwise count plot (p × 3 + FDR anova, sign rule, minimum run Delta 4 / Theta 2 / Alpha 1, edge rule); arrow direction and colour from the condition with the larger |spline z| (New teal, Recent red, Old gold); dotted = both conditions |z| > 1.96 in opposite directions; region colour = |difference| region spline z (purple). Arrows (cells): New − Recent Delta 149, Theta 141, Alpha 87; New − Old Delta 295, Theta 210, Alpha 115.

**Delta Within day vs Between days at 281, 438, 750 ms:** `movies/gc_within_minus_between_days_frames3_delta_bonf3_fdranova[_127mm].svg`/`.png` (6, 9, 5 connections; print version with `width_mm=127.5 used_labels`).

**Theta Within day vs Between days at 281, 438, 750 ms:** `Theta/movies/gc_within_minus_between_days_frames3_theta_bonf3_fdranova[_127mm].svg`/`.png` (10, 7, 4 connections).

**Alpha Within day vs Between days at 188, 438, 844 ms:** `Alpha/movies/gc_within_minus_between_days_frames3_alpha_bonf3_fdranova[_127mm].svg`/`.png` (10, 2, 3 connections).

**Alpha Within day vs Between days windows:** `Alpha/movies/gc_within_minus_between_days_windows_alpha_bonf3_fdranova[_127mm].svg`/`.png`: 156–281, 406–500, 781–906 ms (12, 6, 9 connections), each connection drawn at its within-window peak.

**New vs Recent and New vs Old region plots:** `{,Theta/,Alpha/}movies/region_timeline_new_vs_{recent,old}_<band>_bonf3_fdranova.svg`/`.png`/`.csv`: New | Recent (or Old) | difference, region × time, spline z with independent SEs, only regions with a significant contrast, rows ordered by the contrast panel. Tables from `scripts/pairwise_region_tables.py` (condition panels: stage spline band excludes 0, sign rule, minimum run Delta 4 / Theta 2 / Alpha 1, edge rule; contrast panels: the pairwise contrast cells), plotted with `region_timeline_3panel.py … spline_indep bonf3 fdranova contrast_only pair=New,Recent|New,Old`. Regions: New − Recent Delta 27, Theta 25, Alpha 20; New − Old Delta 29, Theta 29, Alpha 21.

**Clustering of significant windows by time course:** `{,Theta/,Alpha/}movies/cluster_new_vs_seen_before_<band>_bonf3_fdranova.svg`/`.png`/`.csv` and `…/cluster_within_vs_between_days_<band>_bonf3_fdranova.*` (`scripts/cluster_contrast_timecourses.py <cells.csv> <out_prefix> <band> new_vs_seen|recent_vs_old`). Unit = one significant window of one connection (main selection); feature = |contrast spline z| inside the window, 0 outside, Gaussian-smoothed (σ = 62.5 ms); 1 − correlation distance, average linkage; k = best silhouette (k = 2–8) among solutions whose clusters all have ≥ 3 windows; clusters numbered by the peak of their mean profile. Descriptive only (the windows were selected as significant). k: New vs seen before Delta 2, Theta 5, Alpha 7; Within vs Between days Delta 3, Theta 4, Alpha 7.

**Clustering of significant connections by whole time course:** `{,Theta/,Alpha/}movies/cluster_full_new_vs_seen_before_<band>_bonf3_fdranova.*` and `…/cluster_full_within_vs_between_days_<band>_bonf3_fdranova.*` (`scripts/cluster_contrast_full_timecourse.py <cells.csv> <full.csv> <out_prefix> <band> new_vs_seen|recent_vs_old`; full contrast = `tables/new_vs_familiar_spline.csv` or `ROIs_all_full_contrast_set.csv` Old − Recent flipped). Unit = every significant connection (once, even with two windows); feature = its full contrast spline z over 0–1 s, signed so the strongest significant cell is positive; 1 − correlation distance, average linkage; k by silhouette (clusters ≥ 3 connections). Dots mark significant cells. k: New vs seen before Delta 2, Theta 2, Alpha 4; Within vs Between days Delta 4, Theta 4, Alpha 2 (silhouette 0.34–0.57).

**Time-course clusters on the flatmap:** `{,Theta/,Alpha/}movies/cluster_full_flatmap_{new_vs_seen_before,within_vs_between_days}_<band>_bonf3_fdranova.svg`/`.png` (`scripts/cluster_flatmap.py <cluster_full_….csv> <out> <title> [recent_vs_old]`). First panel: all significant connections with arrow colour = cluster (same colours as the cluster heatmaps); then one panel per cluster with its regions tinted. Direction and line style (solid = New / Within day, dashed = Seen before / Between days) from the stronger condition at the strongest significant time point; width = |contrast z|.

**Clustering across bands:** `movies/cluster_multiband_{new_vs_seen_before,within_vs_between_days}_bonf3_fdranova.svg`/`.png`/`.csv` (`scripts/cluster_contrast_multiband.py <scratch_data_root> <out_prefix> new_vs_seen|recent_vs_old`) and flatmaps `movies/cluster_multiband_flatmap_*` (`cluster_flatmap.py`). Unit = connection significant in any band; feature = full contrast spline z of Delta | Theta | Alpha joined (3 × 33 points), one sign per connection (strongest significant cell positive). Alpha pairs named the other way round (26) are renamed to the Delta name with the sign flipped. Null: each band segment circularly shifted independently (500 permutations). New vs seen before: 83 connections, k = 2 (early ~250 ms in Delta and Theta: 42; late ~700 ms + Alpha: 41), silhouette 0.21 vs null 95% 0.17, p = 0.002. Within vs Between days: 76 connections, k = 2, silhouette 0.18 vs null 95% 0.21, p = 0.75.

**Clustering with dominant-flow orientation (`orient=dom`):** `{,Theta/,Alpha/}movies/cluster_dom_{new_vs_seen_before,within_vs_between_days}_<band>_bonf3_fdranova.*`, `movies/cluster_dom_multiband_*` and flatmaps `…cluster_dom_flatmap_*` / `movies/cluster_dom_multiband_flatmap_*`. As the whole-time-course clustering, but each connection is written in the direction of the dominant flow at its strongest significant cell, so + = New (Within day) has the larger flow and − = Seen before (Between days); the condition is therefore part of the feature (teal/orange or red/gold colour scale). Null: circular shifts (single band) or independent shifts per band (joined), 500 permutations. Joined New vs seen before: 83 connections, k = 2, silhouette 0.21 vs null 95% 0.17, p = 0.002 — C1 (52) New early (≤ 500 ms, Delta/Theta) → Seen before late; C2 (31) Seen before early (Theta ~250 ms) → New late (~750 ms, all bands). Joined Within vs Between days: p = 0.81. Single band: only Alpha exceeds the null (New vs seen p = 0.04, Within vs Between p = 0.02).

**Clustering New- and Seen-before-dominant connections separately (`only=new|seen`, implies `orient=dom`):** `{,Theta/,Alpha/}movies/cluster_dom_only_{new,seen}_new_vs_seen_before_<band>_bonf3_fdranova.*`, `movies/cluster_dom_only_{new,seen}_multiband_new_vs_seen_before_bonf3_fdranova.*` and flatmaps `…cluster_dom_only_{new,seen}[_multiband]_flatmap_*`. A connection enters a set if at least one of its significant windows has its peak dominated by that condition (windows of both conditions → both sets); orientation and label from its strongest such window peak. Joined bands: New 49 connections, k = 2, silhouette 0.23 (null 95% 0.20, p = 0.002); Seen before 42, k = 2, 0.22 (0.21, p = 0.03). No single band exceeds the null; Delta and Theta Seen before have no solution with all clusters ≥ 3.
Same for Within day vs Between days: `…cluster_dom_only_{within,between}_within_vs_between_days_*`, `…_multiband_*` and flatmaps. Joined bands: Within day 48 connections, k = 2, silhouette 0.21 (null 95% 0.24, p = 0.62); Between days 41, k = 5, 0.21 (0.21, p = 0.08). Single bands: only Alpha Within day exceeds the null (k = 4, 0.41, p = 0.04); Theta Within day has no solution with all clusters ≥ 3.

**Arrows coloured by peak time:** `movies/peak_time_flatmap_new_vs_seen_before_{new,seen}_bonf3_fdranova.svg`/`.png`/`.csv` (`scripts/peak_time_flatmap.py <out> new|seen [recent_vs_old]`). One panel per band; every significant window (main selection) whose peak is dominated by that condition, arrow colour = peak time (plasma, 0–1000 ms), direction = that condition's flow at the peak, width = |contrast z|. Windows: New Delta 22, Theta 25, Alpha 21; Seen before 16, 18, 17.
