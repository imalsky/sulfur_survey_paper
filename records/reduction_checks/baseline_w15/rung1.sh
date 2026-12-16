#!/bin/bash
# Rung 1 of the WASP-15b baseline: our Stage 1 from the raw files with the published Stage 1 control file, then
# the published Stage 2-5 files (Eureka! 1.4 as released, with the clip values that reproduce the published
# light curves). One lane per detector; a lane starts when its marker files exist.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
RUN=$P/scratch/baseline_w15/rung1
RB=$P/records/reduction_checks/baseline_w15/run_baseline.py
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
LOG=$RUN/run.log
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
step() {  # step CPUS THREADS NAME ARGS...
    local cpus=$1 threads=$2 name=$3 t0=$SECONDS rc
    shift 3
    OMP_NUM_THREADS=$threads MKL_NUM_THREADS=$threads OPENBLAS_NUM_THREADS=$threads NUMEXPR_NUM_THREADS=$threads \
        timeout 100m taskset -c "$cpus" "$PY" -E -s "$RB" "$RUN" "$@" >> "$RUN/logs/$name.log" 2>&1
    rc=$?
    say "$name rc=$rc ($((SECONDS - t0)) s)"
    return $rc
}
lane() {  # lane DET CPUS MARKER...: wait for the markers, then Stages 1 to 5
    local det=$1 cpus=$2 n=0 m
    shift 2
    for m in "$@"; do
        until [ -e "$m" ] || [ $n -ge 240 ]; do sleep 60; n=$((n + 1)); done
        [ -e "$m" ] || { say "$det STOP: $m did not appear in 4 hours"; return 1; }
    done
    step "$cpus" 1 "s1_$det" "$det" 1 shipped || return 1
    step "$cpus" 4 "s2_$det" "$det" 2 shipped || return 1
    step "$cpus" 4 "s3_$det" "$det" 3 shipped || return 1
    step "$cpus" 4 "s4_$det" "$det" 4 shipped R100 || return 1
    date '+%F %T' > "$RUN/S4_DONE_$det"
    step "$cpus" 1 "s5_$det" "$det" 5 shipped R100 || return 1
    date '+%F %T' > "$RUN/DONE_$det"
}
say "start (pid $$)"
lane nrs2 20-27 & a=$!
lane nrs1 28-35 "$RUN/DOWNLOADED" "$P/scratch/baseline_w15/nrs2_diag/NOCLIP_DONE" & b=$!
wait $a; ra=$?
wait $b; rb=$?
[ $ra -eq 0 ] && [ $rb -eq 0 ] && date '+%F %T' > "$RUN/ALL_DONE" || date '+%F %T' > "$RUN/FAILED"
say "end ($ra $rb)"
