#!/bin/bash
# Channel fits of run_steps.py in parallel: one chunk per CPU, each under timeout 90m.
# usage: run_steps.sh CPUS STRIDE SETUPS [--ramp-start=white]
#   CPUS    CPU list for taskset, e.g. 20-31 or 8,9,10; its length is the number of chunks N
#   STRIDE  every STRIDE-th of the 293 channels is fitted (1: all)
#   SETUPS  comma-separated names from run_steps.py SETUPS, e.g. line,line_ramp
#   --ramp-start=white  ramp setups only: channel r0, r1 start at the setup's own white-light values
# The white-light fit of each setup (run_steps.py RUN_DIR, no K N STRIDE) must exist first.
# Writes run/S5_s<STRIDE>_n<N>_<SETUPS>[_rampwhite]_DONE or _FAILED, and logs in logs/.
set -u
if [ $# -lt 3 ] || [ $# -gt 4 ] || { [ $# -eq 4 ] && [ "$4" != "--ramp-start=white" ]; }; then
    sed -n 2,9p "$0"
    exit 2
fi
cpus=$1
stride=$2
setups=$3
extra=()
suffix=""
if [ $# -eq 4 ]; then
    extra=("$4")
    suffix="_rampwhite"
fi
S=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/baseline_prism/steps
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
list=()
for part in ${cpus//,/ }; do
    if [[ $part == *-* ]]; then
        list+=($(seq "${part%-*}" "${part#*-}"))
    else
        list+=("$part")
    fi
done
n=${#list[@]}
tag="s${stride}_n${n}"
mark="$S/run/S5_${tag}_${setups//,/_}${suffix}"
mkdir -p "$S/logs" "$S/run"
rm -f "${mark}_DONE" "${mark}_FAILED"
cd "$S" || exit 1
pids=()
for k in $(seq 0 $((n - 1))); do
    kk=$(printf %02d "$k")
    timeout 90m taskset -c "${list[$k]}" "$PY" -I "$S/run_steps.py" "$S/run" "$k" "$n" "$stride" \
        "--setups=$setups" "${extra[@]}" > "$S/logs/${tag}_${setups//,/_}${suffix}_k${kk}.log" 2>&1 &
    pids+=($!)
done
failed=0
for pid in "${pids[@]}"; do
    wait "$pid" || failed=$((failed + 1))
done
if [ "$failed" -eq 0 ]; then
    date '+%F %T' > "${mark}_DONE"
else
    echo "$failed of $n chunks failed at $(date '+%F %T')" > "${mark}_FAILED"
fi
