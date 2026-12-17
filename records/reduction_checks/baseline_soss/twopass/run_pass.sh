#!/bin/bash
# Run parts of one pass of the HAT-P-12b SOSS reduction with run_pass.py, timed, with markers.
#
# usage: run_pass.sh WORK_DIR CONFIG PARTS [RUN_PASS_ARGS...]
#        e.g. run_pass.sh /abs/fp /abs/firstpass.yaml "1a 1b 2" --first-pass
#
# Parts: 1a (one process on CPU 35), 1b (one process per segment on CPUs 35, 37, 38), 2 and 3 (CPU 35). For each part:
# removes its markers, runs run_pass.py under /usr/bin/time -v, logs to logs/<name>_part_<p>.log (<name> is the
# work folder's name; 1b one log per segment), logs the size of the work folder before and after, and writes
# WORK_DIR/markers/part_<p>.DONE or .FAILED; stops at the first failure. After part 1b succeeds, the jump files
# are deleted (they are only the ramp fit's input) and the deletion is logged. Launch as a user unit.
set -euo pipefail

HERE=$(dirname "$(readlink -f "$0")")
PY=/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python
MAIN_CPU=35
SEG_CPUS=(35 37 38)
SEGS=(seg001 seg002 seg003)

export CRDS_PATH=/scratch/imalsky/crds_cache
export CRDS_SERVER_URL=https://jwst-crds.stsci.edu
export CRDS_CONTEXT=jwst_1293.pmap  # forced by the record's run_DMS.py
export TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MPLBACKEND=Agg

if [ $# -lt 3 ]; then
    echo "usage: run_pass.sh WORK_DIR CONFIG PARTS [RUN_PASS_ARGS...]" >&2
    exit 2
fi
WORK=$1
CONFIG=$2
PARTS=$3
shift 3
NAME=$(basename "$WORK")
mkdir -p "$WORK/markers" "$HERE/logs"
for part in ${PARTS//,/ }; do
    case $part in
        1a | 1b | 2 | 3) ;;
        *) echo "part must be 1a, 1b, 2 or 3, got '$part'" >&2; exit 2 ;;
    esac
    log=$HERE/logs/${NAME}_part_$part.log
    rm -f "$WORK/markers/part_$part.DONE" "$WORK/markers/part_$part.FAILED"
    start=$(date +%s)
    echo "part $part start $(date -Is) work_bytes $(du -sb "$WORK" | cut -f1)" >> "$log"
    set +e
    if [ "$part" = 1b ]; then
        pids=()
        for i in 0 1 2; do
            /usr/bin/time -v taskset -c "${SEG_CPUS[$i]}" "$PY" -E -s "$HERE/run_pass.py" "$CONFIG" "1b-${SEGS[$i]}" \
                --work-dir "$WORK" "$@" >> "$HERE/logs/${NAME}_part_1b-${SEGS[$i]}.log" 2>&1 &
            pids+=($!)
        done
        rc=0
        for pid in "${pids[@]}"; do
            wait "$pid" || rc=$?
        done
    else
        /usr/bin/time -v taskset -c $MAIN_CPU "$PY" -E -s "$HERE/run_pass.py" "$CONFIG" "$part" --work-dir "$WORK" \
            "$@" >> "$log" 2>&1
        rc=$?
    fi
    set -e
    end=$(date +%s)
    echo "part $part end $(date -Is) rc $rc work_bytes $(du -sb "$WORK" | cut -f1)" >> "$log"
    if [ $rc -ne 0 ]; then
        printf 'exit %d\nwall_s %d\nlog %s\n' $rc $((end - start)) "$log" > "$WORK/markers/part_$part.FAILED"
        exit $rc
    fi
    if [ "$part" = 1b ]; then
        for f in "$WORK"/pipeline_outputs_directory/Stage1/*_jump.fits; do
            echo "deleting $f ($(stat -c %s "$f") bytes) after a successful ramp fit" >> "$log"
            rm -f "$f"
        done
    fi
    printf 'start %s\nend %s\nwall_s %d\n' "$(date -Is -d @"$start")" "$(date -Is -d @"$end")" \
        $((end - start)) > "$WORK/markers/part_$part.DONE"
done
