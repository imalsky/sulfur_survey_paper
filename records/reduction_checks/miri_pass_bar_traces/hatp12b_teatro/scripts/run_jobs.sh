#!/bin/bash
# Run Stage 5 channel fits from a job list, NPAR at a time, through the production driver's s5chunk entry
# (frozen 1d02cd8, seed 1000 + channel). Adapted from records/reduction_checks/miri_pass_bar_traces/run_jobs_h12_frozen.sh.
# usage: run_jobs.sh JOBLIST NPAR MARKER   (JOBLIST lines: VARIANT CHANNEL); touches MARKER when all are done.
set -u
JOBLIST=$1; NPAR=$2; MARKER=$3
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_miri_why
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
DRV=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/1d02cd8/code/reduction_pipeline/reduce.py
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
one() {
  v=$1; ch=$2; d=$W/runs/$v/ecf/chunk$(printf %02d "$ch"); log=$W/logs/${v}_ch$(printf %02d "$ch").log
  [ -e "$d/DONE" ] && return 0
  t0=$(date +%s)
  if "$PY" -I "$DRV" s5chunk "$d" hatp12b_miri_lrs_mirimage $((1000 + ch)) > "$log" 2>&1; then
    echo "$(( $(date +%s) - t0 ))" > "$d/DONE"
  else
    touch "$d/FAILED"
  fi
}
export -f one; export W PY DRV
mkdir -p "$W/logs"
xargs -P "$NPAR" -L 1 bash -c 'one "$0" "$1"' < "$JOBLIST"
touch "$MARKER"
