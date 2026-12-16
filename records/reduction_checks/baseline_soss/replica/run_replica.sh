#!/bin/bash
# Run parts of the lean HAT-P-12b SOSS replica (Zenodo 19356398), timed, with markers.
#
# usage: run_replica.sh PARTS      e.g.  run_replica.sh 1a    run_replica.sh 1b    run_replica.sh "1a 1b 2 3"
#
# Parts: 1a (Stage 1 to the jump step, one process on CPU 35), 1b (ramp fit and gain scale, one process per segment
# on CPUs 35, 37 and 38 side by side), 2 and 3 (one process each on CPU 35). For each part: removes its markers,
# runs run_replica.py under /usr/bin/time -v, logs to logs/part_<p>.log (1b: one log per segment), logs the size of
# out/ before and after, and writes out/markers/part_<p>.DONE (start, end, wall seconds) or .FAILED (exit code);
# stops at the first failure. As a long job, launch it as a user unit. The run of record was launched from the
# work folder; this copy differs only in where the scripts sit (HERE) and in passing --work-dir.
set -euo pipefail

PAPER=/home/imalsky/VULCAN_Project/sulfur_survey_paper
HERE=$PAPER/records/reduction_checks/baseline_soss/replica
WORK=$PAPER/scratch/baseline_soss
OUTDIR=$WORK/out
PY=/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python
CONFIG=$HERE/run_DMS_replica.yaml
MAIN_CPU=35
SEG_CPUS=(35 37 38)  # one ramp-fit process per segment
SEGS=(seg001 seg002 seg003)

export CRDS_PATH=/scratch/imalsky/crds_cache
export CRDS_SERVER_URL=https://jwst-crds.stsci.edu
export CRDS_CONTEXT=jwst_1293.pmap  # forced by the record's run_DMS.py
export TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MPLBACKEND=Agg  # do_plots is True in the record: plots are written to files, never shown

if [ $# -ne 1 ]; then
    echo "usage: run_replica.sh PARTS   (for example \"1a\" or \"1a 1b 2 3\")" >&2
    exit 2
fi
mkdir -p "$OUTDIR/markers" "$WORK/logs"
for part in ${1//,/ }; do
    case $part in
        1a | 1b | 2 | 3) ;;
        *) echo "part must be 1a, 1b, 2 or 3, got '$part'" >&2; exit 2 ;;
    esac
    log=$WORK/logs/part_$part.log
    rm -f "$OUTDIR/markers/part_$part.DONE" "$OUTDIR/markers/part_$part.FAILED"
    start=$(date +%s)
    echo "part $part start $(date -Is) out_bytes $(du -sb "$OUTDIR" | cut -f1)" >> "$log"
    set +e
    if [ "$part" = 1b ]; then
        pids=()
        for i in 0 1 2; do
            /usr/bin/time -v taskset -c "${SEG_CPUS[$i]}" "$PY" -E -s "$HERE/run_replica.py" "$CONFIG" \
                "1b-${SEGS[$i]}" --work-dir "$OUTDIR" >> "$WORK/logs/part_1b-${SEGS[$i]}.log" 2>&1 &
            pids+=($!)
        done
        rc=0
        for pid in "${pids[@]}"; do
            wait "$pid" || rc=$?
        done
    else
        /usr/bin/time -v taskset -c $MAIN_CPU "$PY" -E -s "$HERE/run_replica.py" "$CONFIG" "$part" \
            --work-dir "$OUTDIR" >> "$log" 2>&1
        rc=$?
    fi
    set -e
    end=$(date +%s)
    echo "part $part end $(date -Is) rc $rc out_bytes $(du -sb "$OUTDIR" | cut -f1)" >> "$log"
    if [ $rc -eq 0 ]; then
        printf 'start %s\nend %s\nwall_s %d\n' "$(date -Is -d @"$start")" "$(date -Is -d @"$end")" \
            $((end - start)) > "$OUTDIR/markers/part_$part.DONE"
    else
        printf 'exit %d\nwall_s %d\nlog %s\n' $rc $((end - start)) "$log" > "$OUTDIR/markers/part_$part.FAILED"
        exit $rc
    fi
done
