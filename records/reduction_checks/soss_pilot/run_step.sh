#!/bin/bash
# usage: run_step.sh NAME COMMAND...   Runs COMMAND pinned to CPUs 60-63, logs to logs/NAME.log,
# and writes markers/NAME.done (exit 0) or markers/NAME.failed (with the exit code and wall time).
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/soss_pilot
name=$1; shift
export TMPDIR=/home/imalsky/tmp CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu
export CRDS_CONTEXT=jwst_1535.pmap MPLBACKEND=Agg
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4
rm -f "$P/markers/$name.done" "$P/markers/$name.failed"
t0=$(date +%s)
echo "START $(date -Is) $*" >> "$P/logs/$name.log"
taskset -c 60-63 "$@" >> "$P/logs/$name.log" 2>&1
rc=$?
t1=$(date +%s)
echo "END $(date -Is) rc=$rc wall_s=$((t1 - t0))" >> "$P/logs/$name.log"
if [ $rc -eq 0 ]; then echo "wall_s=$((t1 - t0))" > "$P/markers/$name.done"; else echo "rc=$rc wall_s=$((t1 - t0))" > "$P/markers/$name.failed"; fi
