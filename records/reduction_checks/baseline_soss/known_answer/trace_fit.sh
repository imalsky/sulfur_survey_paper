#!/bin/bash
# Every variant of trace_fit.py on CPUs 28-35; writes trace_fit.log beside this script.
# usage: trace_fit.sh LD_DATA_DIR WORK_DIR   (LD_DATA_DIR holds ExoTiC-LD's stagger/; WORK_DIR gets the depth tables)
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd)
LD=$1
W=$2
PY=/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
F="Stage3/GSC 03033-00706_box_spectra_fullres.fits"
NEW="$P/data/inhouse_reductions/HAT-P-12b_SOSS/exotedrf/secondpass/pipeline_outputs_directory/$F"
REC="$P/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/pipeline_outputs_directory/$F"
export MPLBACKEND=Agg OMP_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
mkdir -p "$W"
run() { local cpu=$1 st=$2 lab=$3; shift 3
    taskset -c "$cpu" "$PY" -E -s "$H/trace_fit.py" "$st" "$lab" "$W/$lab.csv" --ld-data "$LD" "$@" 2>&1 | grep "^$lab " > "$W/$lab.log"; }
run 28 "$REC" a_record_stage3 &
run 29 "$NEW" b_ours_stage3 &
run 30 "$NEW" c_spot --spot &
run 31 "$NEW" d_linear --linear &
run 32 "$NEW" e_our_ld --our-ld &
run 33 "$NEW" f_our_orbit --our-orbit &
run 34 "$NEW" g_all_four --spot --linear --our-ld --our-orbit &
run 35 "$NEW" h_all_four_eureka_lc --spot --linear --our-ld --our-orbit --eureka-lc &
wait
cat "$W"/[a-h]_*.log > "$H/trace_fit.log"
