#!/bin/bash
# Run a list of jobs on CPUs 28-34, one job per CPU, and write a marker per group of jobs when that group ends.
# usage: pool.sh JOBFILE [CPU ...]   (default CPUs 28-34)
#   JOBFILE: one job per line, "GROUP_MARKER_PATH<TAB>LOG_PATH<TAB>ARGS..." where ARGS are passed to run_stage.py.
#   When every job of one marker path has ended, <marker>.DONE (or <marker>.FAILED, listing failed logs) is written.
set -u
M=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/pilots/miri
SCRIPTS=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/pilot_w39/scripts
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
CPUS=(28 29 30 31 32 33 34)
[ $# -gt 1 ] && CPUS=("${@:2}")
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=${CRDS_CONTEXT:-jwst_1535.pmap}
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mapfile -t JOBS < "$1"
declare -A left fails slot_pid slot_job
for line in "${JOBS[@]}"; do
    mk=${line%%$'\t'*}
    left[$mk]=$(( ${left[$mk]:-0} + 1 ))
    rm -f "$mk.DONE" "$mk.FAILED"
done
finish() {  # $1 job line, $2 exit status
    local mk=${1%%$'\t'*} rest=${1#*$'\t'}
    local log=${rest%%$'\t'*}
    [ "$2" -ne 0 ] && fails[$mk]="${fails[$mk]:-} $log"
    left[$mk]=$(( ${left[$mk]} - 1 ))
    if [ "${left[$mk]}" -eq 0 ]; then
        if [ -z "${fails[$mk]:-}" ]; then date '+%F %T' > "$mk.DONE"; else echo "${fails[$mk]}" > "$mk.FAILED"; fi
    fi
}
next=0
while [ $next -lt ${#JOBS[@]} ] || [ ${#slot_pid[@]} -gt 0 ]; do
    for c in "${CPUS[@]}"; do
        pid=${slot_pid[$c]:-}
        if [ -n "$pid" ] && ! kill -0 "$pid" 2>/dev/null; then
            wait "$pid"; st=$?
            finish "${slot_job[$c]}" "$st"
            unset "slot_pid[$c]" "slot_job[$c]"
            pid=""
        fi
        if [ -z "$pid" ] && [ $next -lt ${#JOBS[@]} ]; then
            line=${JOBS[$next]}; next=$((next + 1))
            rest=${line#*$'\t'}; log=${rest%%$'\t'*}; args=${rest#*$'\t'}
            mkdir -p "$(dirname "$log")"
            IFS=$'\t' read -r -a argv <<< "$args"
            ( timeout 95m taskset -c "$c" $PY -I -B $SCRIPTS/run_stage.py "${argv[@]}" > "$log" 2>&1 ) &
            slot_pid[$c]=$!; slot_job[$c]=$line
            echo "$(date '+%F %T') CPU $c start: $args"
        fi
    done
    sleep 15
done
echo "$(date '+%F %T') pool finished"
