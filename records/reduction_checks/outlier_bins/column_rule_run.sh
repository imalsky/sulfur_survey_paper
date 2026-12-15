#!/bin/bash
# Column-rule test (register test set 2): Stage 4-5 of WASP-166b and HAT-P-30b from their kept Stage 3 output, with
# Eureka!'s default column test (m7) and with that plus the static-DQ column mask (m7dq). Writes <tree>/DONE or FAILED.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
T=$P/scratch/colrule
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
LOG=$T/run.log
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
one() {  # one CPUS NAME TARGET SRC_TREE VARIANT DETS LIST_DET XLO XHI
    local cpus=$1 name=$2 t=$3 src=$4 v=$5 dets=$6 det g t0
    local D=$T/$name/code/reduction_pipeline R=$T/$name/data/inhouse_reductions/$t
    rm -rf "${T:?}/$name"; mkdir -p "$D" "$R/logs" || return 1
    cp -r "$src/code/reduction_pipeline/." "$D/" || return 1
    for det in $dets; do
        mkdir -p "$R/$det" && ln -sfn "$src/data/inhouse_reductions/$t/$det/Stage3" "$R/$det/Stage3" || return 1
    done
    # The Stage 4 template is shared by a target's detectors, so a tree carries the DQ list of one detector
    # (LIST_DET) and only that detector's result is read from it.
    "$PY" -I "$T/apply.py" "$D" "$v" "$T/dq_${t}_$7.txt" "$8" "$9" >> "$LOG" 2>&1 || return 1
    for det in $dets; do for g in sci pub; do
        t0=$SECONDS
        timeout 2h taskset -c "$cpus" "$PY" -E -s "$D/reduce.py" "$t" "$det" s4 $g >> "$R/logs/${det}_stage4_$g.log" 2>&1 || { say "$name $det s4 $g FAILED"; return 1; }
        say "$name ${det}_stage4_$g ok ($(( SECONDS - t0 )) s)"
    done; done
    t0=$SECONDS
    timeout 3h taskset -c "$cpus" "$PY" -E -s "$D/white_fit.py" "$t" >> "$R/logs/white_fit.log" 2>&1 || { say "$name white_fit FAILED"; return 1; }
    say "$name white_fit ok ($(( SECONDS - t0 )) s)"
    for g in sci pub; do
        t0=$SECONDS
        timeout 5h taskset -c "$cpus" "$PY" -E -s "$D/reduce.py" "$t" s5 $g >> "$R/logs/stage5_$g.log" 2>&1 || { say "$name s5 $g FAILED"; return 1; }
        say "$name stage5_$g ok ($(( SECONDS - t0 )) s)"
    done
    timeout 30m taskset -c "$cpus" "$PY" -E -s "$D/compare.py" "$t" >> "$R/logs/compare.log" 2>&1
    [ -e "$R/compare.json" ]
}
go() { if one "$@"; then date '+%F %T' > "$T/$2/DONE"; else mkdir -p "$T/$2"; date '+%F %T' > "$T/$2/FAILED"; say "$2 FAILED"; fi; }
rm -f "$T/ALL_DONE"
say "start (pid $$)"
W=$P/scratch/w166_diag/both
H=$P/scratch/h30_set1/base
( go "$1" w166_m7 WASP-166b "$W" m7 nrs1 nrs1 766 2040; go "$1" w166_m7dq WASP-166b "$W" m7dq nrs1 nrs1 766 2040 ) &
( go "$2" h30_m7 HAT-P-30b "$H" m7 "nrs1 nrs2" nrs1 600 2040
  go "$2" h30_m7dq_nrs1 HAT-P-30b "$H" m7dq "nrs1 nrs2" nrs1 600 2040
  go "$2" h30_m7dq_nrs2 HAT-P-30b "$H" m7dq "nrs1 nrs2" nrs2 5 2040 ) &
wait
date '+%F %T' > "$T/ALL_DONE"
say "end"
