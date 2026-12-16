#!/bin/bash
# WASP-39b PRISM, first rung: the record's Stage 5 file on the record's own light curves, 12 chunks on CPUs 20-31.
# usage: rung0_s5.sh FIT STRIDE   (FIT: lsq or short; every STRIDE-th channel is fitted)
set -u
fit=$1
stride=$2
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
R=$P/scratch/baseline_prism/rung0
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p "$R/logs"
rm -f "$R/S5_${fit}_DONE" "$R/S5_${fit}_FAILED"
pids=()
for k in $(seq 0 11); do
    timeout 95m taskset -c $((20 + k)) /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s \
        "$P/records/reduction_checks/baseline_prism/run_baseline.py" "$R" 5 "$k" 12 "$stride" "$fit" \
        > "$R/logs/s5_${fit}_chunk$(printf %02d "$k").log" 2>&1 &
    pids+=($!)
done
failed=0
for pid in "${pids[@]}"; do
    wait "$pid" || failed=$((failed + 1))
done
if [ "$failed" -eq 0 ]; then
    date '+%F %T' > "$R/S5_${fit}_DONE"
else
    echo "$failed chunks failed at $(date '+%F %T')" > "$R/S5_${fit}_FAILED"
fi
