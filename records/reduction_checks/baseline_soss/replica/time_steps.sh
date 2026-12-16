#!/bin/bash
# Time the replica's step groups on the throwaway sample and run the per-segment ramp-fit split test.
#
# usage: time_steps.sh [stage2]     (stage2: resume at Stage 2, after a finished Stage 1 sample run)
#
# Runs time_steps.py: prepare, stage1a (CPU 35), the ramp fit of both sample segments in one process (CPU 35) beside
# that of seg001 alone (CPU 37), compare, stage2 and stage3 (CPU 35), each under /usr/bin/time -v, logging to
# logs/timing.log (the alone run to logs/timing_alone.log). Writes timing/markers/timing.DONE or timing.FAILED.
set -Eeuo pipefail

PAPER=/home/imalsky/VULCAN_Project/sulfur_survey_paper
HERE=$PAPER/records/reduction_checks/baseline_soss/replica
WORK=$PAPER/scratch/baseline_soss
PY=/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python
CONFIG=$HERE/run_DMS_replica.yaml
LOG=$WORK/logs/timing.log
MARK=$WORK/timing/markers

export CRDS_PATH=/scratch/imalsky/crds_cache
export CRDS_SERVER_URL=https://jwst-crds.stsci.edu
export CRDS_CONTEXT=jwst_1293.pmap
export TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MPLBACKEND=Agg

mkdir -p "$MARK"
rm -f "$MARK/timing.DONE" "$MARK/timing.FAILED"
trap 'echo "failed at line $LINENO" > "$MARK/timing.FAILED"' ERR
step() {  # step CPU ACTION [ARGS...]
    local cpu=$1
    shift
    echo "=== $* start $(date -Is)" >> "$LOG"
    /usr/bin/time -v taskset -c "$cpu" "$PY" -E -s "$HERE/time_steps.py" "$CONFIG" "$@" \
        --timing-dir "$WORK/timing" >> "$LOG" 2>&1
    echo "=== $* end $(date -Is)" >> "$LOG"
}
if [ "${1:-}" != stage2 ]; then
    step 35 prepare
    step 35 stage1a
    /usr/bin/time -v taskset -c 37 "$PY" -E -s "$HERE/time_steps.py" "$CONFIG" rampfit --segments seg001 \
        --dest alone --timing-dir "$WORK/timing" >> "$WORK/logs/timing_alone.log" 2>&1 &
    alone=$!
    step 35 rampfit --segments seg001 seg002 --dest both
    wait $alone
    step 35 compare
fi
step 35 stage2
step 35 stage3
date -Is > "$MARK/timing.DONE"
