#!/bin/bash
# Known-answer run of HAT-P-30b 3838/5 from raw data on a copy of the driver. Stage 1-2 output and the uncal are
# kept, so later runs can change one setting from any stage. Writes BASE_DONE or BASE_FAILED beside this script.
set -u
T=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h30_test
D=$T/code/reduction_pipeline
R=$T/data/inhouse_reductions/HAT-P-30b
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
t=HAT-P-30b
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=20 MKL_NUM_THREADS=20 OPENBLAS_NUM_THREADS=20 NUMEXPR_NUM_THREADS=20
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
LOG=$T/run.log
mkdir -p "$R/logs"

say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
fail() { say "FAILED: $*"; echo "$*" > "$T/BASE_FAILED"; exit 1; }

# step NAME CPUS TIMEOUT CMD...
step() {
    local name=$1 cpus=$2 lim=$3
    shift 3
    say "$name start (CPUs $cpus)"
    local t0=$SECONDS
    timeout "$lim" taskset -c "$cpus" "$@" >> "$R/logs/$name.log" 2>&1
    local rc=$?
    say "$name rc=$rc ($(( (SECONDS - t0) / 60 )) min)"
    return $rc
}

lane() {  # lane DETECTOR CPUS: Stages 1-3 of one detector
    local st
    for st in 1 2 3; do
        step "${1}_stage$st" "$2" 4h "$PY" -E -s "$D/reduce.py" $t "$1" stage "$st" || return 1
    done
}

rm -f "$T/BASE_DONE" "$T/BASE_FAILED"
say "run start (pid $$)"
ok=0
for n in 1 2 3 4; do
    if step "download_attempt$n" 28-67 3h "$PY" -I "$D/query_mast.py" 3838 5 "$R/uncal" download nrs1+nrs2; then
        ok=1
        break
    fi
    sleep 120
done
[ $ok -eq 1 ] || fail "download gave up after 4 attempts"

lane nrs1 28-47 &
p1=$!
lane nrs2 48-67 &
p2=$!
wait $p1 || fail "nrs1 Stages 1-3"
wait $p2 || fail "nrs2 Stages 1-3"

export OMP_NUM_THREADS=30 MKL_NUM_THREADS=30 OPENBLAS_NUM_THREADS=30 NUMEXPR_NUM_THREADS=30
for det in nrs1 nrs2; do
    for v in sci pub; do
        step "${det}_stage4_$v" 28-67 1h "$PY" -E -s "$D/reduce.py" $t "$det" s4 "$v" || fail "${det} stage4 $v"
    done
done
step white_fit 28-67 2h "$PY" -E -s "$D/white_fit.py" $t || fail "white_fit"
for v in sci pub; do
    step "stage5_$v" 28-67 10h "$PY" -E -s "$D/reduce.py" $t s5 "$v" || fail "stage5 $v"
done
step compare 28-67 30m "$PY" -E -s "$D/compare.py" $t || fail "compare (the pass bar or a guard)"
grep -E '^(nrs|PASS|FAIL)' "$R/logs/compare.log" >> "$LOG"
date '+%F %T' > "$T/BASE_DONE"
say "run end"
