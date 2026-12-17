#!/bin/bash
# The record-light-curve reference: records/reduction_checks/baseline_miri/run_fit.py `record` setup (least squares),
# one channel per process on CPUs 28-34, after its white-light pass. Writes runs/reffit/REF_DONE or REF_FAILED.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
M=$P/scratch/pilots/miri
R=$M/runs/reffit
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p "$R/logs"
rm -f "$R/REF_DONE" "$R/REF_FAILED"
cd "$R"
timeout 30m taskset -c 28 $PY -I -B $P/records/reduction_checks/baseline_miri/run_fit.py "$R" lsq --setups=record > "$R/logs/white.log" 2>&1 || { echo white > "$R/REF_FAILED"; exit 1; }
fails=0
for wave in 0 7 14 21; do
    pids=()
    for c in 0 1 2 3 4 5 6; do
        k=$((wave + c))
        timeout 30m taskset -c $((28 + c)) $PY -I -B $P/records/reduction_checks/baseline_miri/run_fit.py "$R" lsq "$k" 28 --setups=record > "$R/logs/ch$k.log" 2>&1 &
        pids+=($!)
    done
    for p in "${pids[@]}"; do wait "$p" || fails=$((fails + 1)); done
done
if [ $fails -eq 0 ]; then date '+%F %T' > "$R/REF_DONE"; else echo "$fails failed" > "$R/REF_FAILED"; fi
