#!/usr/bin/env bash
# Rebuild the condition-specific (gc_hybrid_qc_netflow.mp4) and pooled (gc_pooled_spline_netflow.mp4) movies.
#
# usage: bash flatmap_movies/run_all.sh [data_dir]
#   data_dir: folder with ROIs_all_data_used.csv, ROIs_all_splines.csv, ROIs_all_full_contrast_set.csv.
#             If omitted, ROIs_all_splines.7z from the repo root is extracted to flatmap_movies/data/.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(dirname "$HERE")"
DATA="${1:-$HERE/data}"
S="$HERE/scripts"; T="$HERE/tables"; M="$HERE/movies"
mkdir -p "$T" "$M"

if [ ! -f "$DATA/ROIs_all_data_used.csv" ]; then
  mkdir -p "$DATA"
  python3 -c "import py7zr, sys; py7zr.SevenZipFile(sys.argv[1]).extractall(sys.argv[2])" \
    "$REPO/ROIs_all_splines.7z" "$DATA"
fi

python3 -W ignore "$S/raw_stats.py"      "$DATA" "$T"     # subject-level raw t statistics
python3 -W ignore "$S/pooled_spline.py"  "$DATA" "$T"     # pooled spline + simultaneous band
python3 -W ignore "$S/new_vs_familiar.py" "$DATA" "$T"    # merged contrast New - (Old+Recent)/2
python3 -W ignore "$S/make_netflow_movie.py" "$DATA" "$T" "$M/gc_hybrid_qc_netflow.mp4" hybrid_qc
python3 -W ignore "$S/make_pooled_movie.py"  "$DATA" "$T" "$M/gc_pooled_spline_netflow.mp4" pooled_spline

python3 -W ignore "$S/region_timeline.py" "$T" "$M/region_timeline_pooled.png"
python3 -W ignore "$S/region_timeline.py" "$T" "$M/region_timeline_pooled_peak.png" peak
python3 -W ignore "$S/make_pooled_movie.py"  "$DATA" "$T" "$M/gc_new_vs_familiar_netflow.mp4" new_vs_familiar
python3 -W ignore "$S/new_vs_familiar_direction.py" "$DATA" "$T" "$M"
python3 -W ignore "$S/three_panel_movie.py" "$DATA" "$T" "$M/gc_new_vs_seen_before_3panel.mp4"
python3 -W ignore "$S/region_timeline_3panel.py" "$T" "$M/region_timeline_new_vs_seen_before.png"
python3 -W ignore "$S/three_panel_movie.py" "$DATA" "$T" "$M/gc_recent_vs_old_3panel.mp4" recent_vs_old
python3 -W ignore "$S/region_timeline_3panel.py" "$T" "$M/region_timeline_recent_vs_old.png" recent_vs_old
python3 -W ignore "$S/three_panel_movie.py" "$DATA" "$T" "$M/gc_recent_vs_old_3panel_spline.mp4" recent_vs_old spline
python3 -W ignore "$S/region_timeline_3panel.py" "$T" "$M/region_timeline_recent_vs_old_spline.png" recent_vs_old spline
python3 -W ignore "$S/three_panel_movie.py" "$DATA" "$T" "$M/gc_recent_vs_old_3panel_spline_indep.mp4" recent_vs_old spline_indep
python3 -W ignore "$S/region_timeline_3panel.py" "$T" "$M/region_timeline_recent_vs_old_spline_indep.png" recent_vs_old spline_indep
python3 -W ignore "$S/three_panel_movie.py" "$DATA" "$T" "$M/gc_new_vs_seen_before_3panel_spline.mp4" new_vs_seen spline
python3 -W ignore "$S/region_timeline_3panel.py" "$T" "$M/region_timeline_new_vs_seen_before_spline.png" new_vs_seen spline
python3 -W ignore "$S/three_panel_movie.py" "$DATA" "$T" "$M/gc_new_vs_seen_before_3panel_spline_indep.mp4" new_vs_seen spline_indep
python3 -W ignore "$S/region_timeline_3panel.py" "$T" "$M/region_timeline_new_vs_seen_before_spline_indep.png" new_vs_seen spline_indep
python3 -W ignore "$S/region_timeline_3panel.py" "$T" "$M/region_timeline_new_vs_seen_before_spline_indep_contrast_only.png" new_vs_seen spline_indep contrast_only
python3 -W ignore "$S/region_timeline_3panel.py" "$T" "$M/region_timeline_recent_vs_old_spline_indep_contrast_only.png" recent_vs_old spline_indep contrast_only
python3 -W ignore "$S/make_netflow_movie.py" "$DATA" "$T" "$M/gc_hybrid_qc_netflow_spline_indep.mp4" hybrid_qc spline_indep
python3 -W ignore "$S/make_pooled_movie.py" "$DATA" "$T" "$M/gc_pooled_spline_netflow_spline_indep.mp4" pooled_spline spline_indep
python3 -W ignore "$S/region_timeline.py" "$T" "$M/region_timeline_pooled_peak_spline_indep.png" peak spline_indep
python3 -W ignore "$S/region_timeline_3panel.py" "$T" "$M/region_timeline_new_vs_seen_before_raw_sharedorder.png" new_vs_seen raw order_from=spline_indep
python3 -W ignore "$S/region_timeline_3panel.py" "$T" "$M/region_timeline_new_vs_seen_before_spline_indep_sharedorder.png" new_vs_seen spline_indep order_from=spline_indep
python3 -W ignore "$S/three_panel_movie.py" "$DATA" "$T" "$M/gc_recent_vs_old_3panel_spline_indep_abs.mp4" recent_vs_old spline_indep abs_contrast
python3 -W ignore "$S/three_panel_movie.py" "$DATA" "$T" "$M/gc_recent_vs_old_3panel_spline_indep_abs_dom.mp4" recent_vs_old spline_indep abs_contrast dominant_arrows
