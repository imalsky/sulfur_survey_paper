#!/bin/bash
# Reduce the phase-1 targets one at a time (run as the systemd user unit "reductions").
# Per target: download uncal (retries), Stages 1-3 per detector, delete uncal and Stage 1-2 output, Stage 4 on
# the science and published grids, joint white-light fit, Stage 5 on both grids, pass-bar comparison.
# Status lines: reductions/queue/queue.log. Markers: reductions/queue/markers/TARGET.{done,failed}.
# A failed step stops that target only. The queue stops when home has under MIN_FREE_GB free.
set -u
R=/home/imalsky/VULCAN_Project/sulfur_survey_paper/reductions
D=$R/driver
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
TARGETS=(WASP-39b HAT-P-26b TOI-1130b WASP-127b WASP-96b HAT-P-12b WASP-166b)
CPUS=24-55
MIN_FREE_GB=25               # stop the queue below this much free home quota (GiB)
UV_UNIT=uv-hd189-200         # CPU-heavy steps wait until this unit is no longer active
UV_POLL_S=300
DL_ATTEMPTS=4
DL_TIMEOUT=3h                # per download attempt
DL_RETRY_WAIT_S=120
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=32 MKL_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 NUMEXPR_NUM_THREADS=32
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
Q=$R/queue
LOG=$Q/queue.log
mkdir -p "$Q/markers" "$TMPDIR"

say() { echo "$(date '+%F %T') $*" >> "$LOG"; }

free_gb() {
    # free home quota in GiB from `quota -w` (1 KiB blocks) for the filesystem holding /home/imalsky
    local dev
    dev=$(df --output=source /home/imalsky | tail -1)
    timeout 60 quota -w | awk -v d="$dev" '$1 == d {printf "%d", ($3 - $2) / 1048576}'
}

wait_for_uv() {
    local state
    state=$(timeout 30 systemctl --user is-active "$UV_UNIT")
    if [ "$state" = active ] || [ "$state" = activating ] || [ "$state" = reloading ]; then
        say "$1 waiting: $UV_UNIT is $state (CPU steps start once it is not active)"
        while true; do
            sleep "$UV_POLL_S"
            state=$(timeout 30 systemctl --user is-active "$UV_UNIT")
            [ "$state" = active ] || [ "$state" = activating ] || [ "$state" = reloading ] || break
        done
        say "$1 $UV_UNIT is now $state: starting CPU steps"
    fi
}

# step TARGET NAME TIMEOUT CMD...: run one step pinned to $CPUS, log it, return its exit code
step() {
    local t=$1 name=$2 lim=$3
    shift 3
    local slog=$R/$t/logs/$name.log
    say "$t $name start"
    local t0=$SECONDS
    timeout "$lim" taskset -c "$CPUS" "$@" >> "$slog" 2>&1
    local rc=$?
    if [ $rc -eq 0 ]; then
        say "$t $name ok ($(( (SECONDS - t0) / 60 )) min)"
    else
        say "$t $name FAILED rc=$rc after $(( (SECONDS - t0) / 60 )) min; last lines of $slog:"
        tail -5 "$slog" | sed 's/^/    /' >> "$LOG"
        echo "$name rc=$rc $(tail -1 "$slog")" > "$Q/markers/$t.failed"
    fi
    return $rc
}

download() {
    local t=$1 prog=$2 obs=$3 dets=$4 n
    for n in $(seq 1 $DL_ATTEMPTS); do
        if step "$t" "download_attempt$n" "$DL_TIMEOUT" \
            "$PY" -I "$D/query_mast.py" "$prog" "$obs" "$R/$t/uncal" download "$dets"; then
            rm -f "$Q/markers/$t.failed"
            return 0
        fi
        [ "$n" -lt $DL_ATTEMPTS ] && { say "$t download retry in $DL_RETRY_WAIT_S s"; sleep $DL_RETRY_WAIT_S; }
    done
    return 1
}

run_target() {
    local t=$1 prog obs dets det
    read -r prog obs dets < <("$PY" -E -s -c "
import sys; sys.path.insert(0, '$D')
from reduce import load_targets, detectors
x = load_targets()['$t']; print(x['program'], x['obs'], '+'.join(detectors('$t')))")
    mkdir -p "$R/$t/logs"
    "$PY" -E -s -c "
import csv, sys
ok = [r for r in csv.DictReader(open('$R/manifest.csv')) if (r['planet'], r['program'], r['obs'], r['reduce'], r['event'])
      == ('$t', '$prog', '$obs', 'yes', 'transit')]
sys.exit(0 if len(ok) == 1 else 1)" \
        || { say "$t REFUSED: no accepted transit row for $prog obs $obs in manifest.csv"; echo "not in manifest" > "$Q/markers/$t.failed"; return 1; }
    download "$t" "$prog" "$obs" "$dets" || return 1
    wait_for_uv "$t"
    for det in ${dets//+/ }; do
        for st in 1 2 3; do
            step "$t" "${det}_stage$st" 4h "$PY" -E -s "$D/reduce.py" "$t" "$det" stage "$st" || return 1
        done
    done
    say "$t deleting uncal and Stage 1-2 output (Stage 3 done for $dets)"
    rm -rf "$R/$t/uncal"
    for det in ${dets//+/ }; do rm -rf "$R/$t/$det/Stage1" "$R/$t/$det/Stage2"; done
    for det in ${dets//+/ }; do
        for v in sci pub; do
            step "$t" "${det}_stage4_$v" 1h "$PY" -E -s "$D/reduce.py" "$t" "$det" s4 "$v" || return 1
        done
    done
    step "$t" white_fit 2h "$PY" -E -s "$D/white_fit.py" "$t" || return 1
    for v in sci pub; do
        step "$t" "stage5_$v" 10h "$PY" -E -s "$D/reduce.py" "$t" s5 "$v" || return 1
    done
    step "$t" compare 30m "$PY" -E -s "$D/compare.py" "$t" || return 1
    grep -E '^(nrs|PASS|FAIL)' "$R/$t/logs/compare.log" | sed "s/^/    $t /" >> "$LOG"
    date '+%F %T' > "$Q/markers/$t.done"
}

say "queue start (pid $$), targets: ${TARGETS[*]}"
for t in "${TARGETS[@]}"; do
    if [ -e "$Q/markers/$t.done" ]; then say "$t already done, skipped"; continue; fi
    rm -f "$Q/markers/$t.failed"
    gb=$(free_gb)
    if [ -z "$gb" ]; then say "STOP: could not read the home quota"; exit 1; fi
    say "$t home quota free: $gb GiB"
    if [ "$gb" -lt $MIN_FREE_GB ]; then say "STOP: $gb GiB free is below $MIN_FREE_GB GiB; queue stopped before $t"; exit 1; fi
    if run_target "$t"; then say "$t DONE"; else say "$t FAILED, moving on"; fi
done
say "queue end"
