#!/bin/bash
# Reduce the visits of TARGETS, any mode, in parallel lanes (run as the systemd user unit "reductions").
# A download loop fetches the targets in order, at most DL_AHEAD targets ahead of the lanes, and only while home has
# MIN_DL_FREE_GB free. Each lane takes the next downloaded target and runs Stages 1-3 per detector, deletes the uncal
# and Stage 1-2 output, then Stage 4 on the science and published grids, each detector's white-light fit, Stage 5 on
# both grids and the pass-bar comparison. Products of an earlier pass after Stage 3 are moved aside first.
# Status lines: data/inhouse_reductions/queue/queue.log. Markers in its markers/ folder: TARGET.downloaded,
# TARGET.claimed (a lane took it), TARGET.staged (uncal deleted), TARGET.done, TARGET.failed. A failed step stops
# that target only.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
R=$P/data/inhouse_reductions
D=$P/code/reduction_pipeline
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
EXOTEDRF_PY=/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python  # SOSS Stages 1-3 (soss_stage123.py)
TARGETS=(WASP-15b WASP-166b HAT-P-12b HAT-P-30b WASP-39b HAT-P-26b TOI-1130b WASP-96b WASP-94Ab NGTS-2b
         HAT-P-1b WASP-107b_G395H WASP-39b_F322W2 HD209458b_F322W2 HD209458b_F444W HD189733b_F322W2 HD189733b_F444W
         WASP-80b_F322W2 WASP-80b_F444W
         WASP-107b_F322W2 WASP-107b_F444W GJ3470b_F322W2 GJ3470b_F444W
         WASP-39b_MIRI_LRS HD209458b_MIRI_LRS HAT-P-12b_MIRI_LRS WASP-80b_MIRI_LRS WASP-107b_MIRI_LRS
         HAT-P-12b_SOSS WASP-39b_SOSS WASP-107b_SOSS WASP-96b_SOSS TOI-1130b_SOSS WASP-166b_SOSS)
LANES=(8-25 26-43 44-61)     # one CPU set per lane, 18 CPUs each: set them inside the free CPUs before a start
DL_CPUS=8-61
DL_AHEAD=2                   # downloaded targets whose uncal is still on disk, at most
MIN_FREE_GB=25               # a lane takes no new target below this much free home quota (GiB)
MIN_DL_FREE_GB=40            # the download loop waits below this much free home quota (GiB); uncal is 3-9 GB a target
UV_UNIT=uv-hd189-200         # CPU-heavy steps wait until this unit is no longer active
POLL_S=60
UV_POLL_S=300
DL_ATTEMPTS=4
DL_TIMEOUT=3h                # per download attempt
DL_RETRY_WAIT_S=120
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=18 MKL_NUM_THREADS=18 OPENBLAS_NUM_THREADS=18 NUMEXPR_NUM_THREADS=18  # CPUs of one lane
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
Q=$R/queue
M=$Q/markers
LOG=$Q/queue.log
mkdir -p "$M" "$TMPDIR"

say() { echo "$(date '+%F %T') $*" >> "$LOG"; }

free_gb() {
    # free home quota in GiB from `quota -w` (1 KiB blocks) for the filesystem holding /home/imalsky
    local dev
    dev=$(df --output=source /home/imalsky | tail -1)
    timeout 60 quota -w | awk -v d="$dev" '$1 == d {printf "%d", ($3 - $2) / 1048576}'
}

uv_running() {
    local state
    state=$(timeout 30 systemctl --user is-active "$UV_UNIT")
    [ "$state" = active ] || [ "$state" = activating ] || [ "$state" = reloading ]
}

wait_for_uv() {
    if uv_running; then
        say "$1 waiting: $UV_UNIT is active (CPU steps start once it is not)"
        while uv_running; do sleep "$UV_POLL_S"; done
        say "$1 $UV_UNIT has ended: starting CPU steps"
    fi
}

# step TARGET NAME TIMEOUT CMD...: run one step pinned to $CPUS, log it, return its exit code
step() {
    local t=$1 name=$2 lim=$3
    shift 3
    local slog=$R/$t/logs/$name.log
    say "$t $name start (CPUs $CPUS)"
    local t0=$SECONDS
    timeout "$lim" taskset -c "$CPUS" "$@" >> "$slog" 2>&1
    local rc=$?
    if [ $rc -eq 0 ]; then
        say "$t $name ok ($(( (SECONDS - t0) / 60 )) min)"
    else
        say "$t $name FAILED rc=$rc after $(( (SECONDS - t0) / 60 )) min; last lines of $slog:"
        tail -5 "$slog" | sed 's/^/    /' >> "$LOG"
        echo "$name rc=$rc $(tail -1 "$slog")" > "$M/$t.failed"
    fi
    return $rc
}

# info TARGET: print "program obs det1+det2 mode"
info() {
    "$PY" -E -s -c "
import sys; sys.path.insert(0, '$D')
from reduce import load_targets, detectors
x = load_targets()['$1']; print(x['program'], x['obs'], '+'.join(detectors('$1')), x['mode'])"
}

in_manifest() {
    "$PY" -E -s -c "
import csv, sys
ok = [r for r in csv.DictReader(open('$R/manifest.csv')) if (r['planet'], r['program'], r['obs'], r['reduce'])
      == ('$1', '$2', '$3', 'yes') and r['event'] in ('transit', 'partial transit, orbit fixed')]
sys.exit(0 if len(ok) == 1 else 1)"
}

# kept_stage3 TARGET DETS: true when every detector's newest Stage 3 run finished under its mode's Stage 1-3
# recipe (reduce.py's STAGE3_COMPLETE record) and the uncal is already deleted
kept_stage3() {
    local det newest
    for det in ${2//+/ }; do
        newest=$(ls -td "$R/$1/$det/Stage3"/S3_* 2>/dev/null | head -1)
        [ -n "$newest" ] || return 1
        "$PY" -E -s -c "
import sys; sys.path.insert(0, '$D')
from reduce import revision_of, stage3_is_current
sys.exit(0 if stage3_is_current('$newest', revision_of('$1')) else 1)" || return 1
    done
    [ ! -d "$R/$1/uncal" ]
}

aside_failed() {
    say "$1 FAILED: could not move earlier products aside ($2); nothing after Stage 3 was run"
    echo "move aside failed: $2" > "$M/$1.failed"
}

finished() { [ -e "$M/$1.done" ] || [ -e "$M/$1.failed" ]; }

on_disk() {  # targets downloaded whose uncal is not yet deleted
    local t n=0
    for t in "${TARGETS[@]}"; do
        [ -e "$M/$t.downloaded" ] && [ ! -e "$M/$t.staged" ] && ! finished "$t" && n=$((n + 1))
    done
    echo $n
}

download_loop() {
    local CPUS=$DL_CPUS t prog obs dets mode files n gb
    for t in "${TARGETS[@]}"; do
        finished "$t" && continue
        mkdir -p "$R/$t/logs"
        read -r prog obs dets mode < <(info "$t")
        files=$dets
        [ "$mode" = SOSS ] && files=nis  # the orders are on one detector
        if ! in_manifest "$t" "$prog" "$obs"; then
            say "$t REFUSED: no accepted transit row for $prog obs $obs in manifest.csv"
            echo "not in manifest" > "$M/$t.failed"
            continue
        fi
        if kept_stage3 "$t" "$dets"; then
            say "$t Stage 3 kept on disk: no download, resume at Stage 4"
            touch "$M/$t.staged"  # before .downloaded, so that no lane sees the target without it
            touch "$M/$t.downloaded"
            continue
        fi
        while true; do
            gb=$(free_gb)
            [ -n "$gb" ] && [ "$gb" -ge $MIN_DL_FREE_GB ] && [ "$(on_disk)" -lt $DL_AHEAD ] && break
            sleep "$POLL_S"
        done
        say "$t download: home quota free $gb GiB"
        for n in $(seq 1 $DL_ATTEMPTS); do
            if step "$t" "download_attempt$n" "$DL_TIMEOUT" \
                "$PY" -I "$D/query_mast.py" "$prog" "$obs" "$R/$t/uncal" download "$files"; then
                rm -f "$M/$t.failed"
                touch "$M/$t.downloaded"
                break
            fi
            [ "$n" -lt $DL_ATTEMPTS ] && { say "$t download retry in $DL_RETRY_WAIT_S s"; sleep $DL_RETRY_WAIT_S; }
        done
        [ -e "$M/$t.downloaded" ] || say "$t FAILED: download gave up after $DL_ATTEMPTS attempts"
    done
    touch "$M/_downloads_finished"
    say "download loop end"
}

# set_aside TARGET DETS: move the Stage 4-5 and white-fit products of an earlier pass aside, so no step reads them
set_aside() {
    local t=$1 dets=$2 det p old
    old=$R/$t/superseded_$(date +%Y%m%d_%H%M%S)
    for det in ${dets//+/ }; do
        for p in "$R/$t/$det"/Stage4_* "$R/$t/$det"/Stage5_* "$R/$t/$det"/bins_*.txt; do
            [ -e "$p" ] || continue
            mkdir -p "$old/$det" || { aside_failed "$t" "mkdir $old/$det"; return 1; }
            mv "$p" "$old/$det/" || { aside_failed "$t" "mv $p"; return 1; }
        done
    done
    for p in "$R/$t/orbit.json" "$R/$t/compare.json" "$R/$t/compare.png" "$R/$t/spectrum"; do
        [ -e "$p" ] || continue
        mkdir -p "$old" || { aside_failed "$t" "mkdir $old"; return 1; }
        mv "$p" "$old/" || { aside_failed "$t" "mv $p"; return 1; }
    done
    [ -d "$old" ] && say "$t earlier Stage 4-5 products moved to $old"
    return 0
}

process() {
    local t=$1 prog obs dets mode det v st
    read -r prog obs dets mode < <(info "$t")
    wait_for_uv "$t"
    set_aside "$t" "$dets" || return 1
    if [ -e "$M/$t.staged" ]; then
        say "$t resuming at Stage 4"
    elif [ "$mode" = SOSS ]; then  # exoTEDRF Stages 1-3, both passes, both orders; it keeps no Stage 1-2 cube
        rm -rf "$R/$t/exotedrf"
        step "$t" soss_stage123 6h "$PY" -E -s "$D/soss_stage123.py" "$t" --exotedrf-python "$EXOTEDRF_PY" || return 1
        say "$t deleting uncal (Stage 3 done for $dets)"
        rm -rf "$R/$t/uncal"
        if [ -e "$R/$t/uncal" ]; then
            say "$t FAILED: uncal folder still on disk after the delete"
            echo "uncal not deleted" > "$M/$t.failed"
            return 1
        fi
        touch "$M/$t.staged"
    else
        for det in ${dets//+/ }; do
            for st in 1 2 3; do
                step "$t" "${det}_stage$st" 4h "$PY" -E -s "$D/reduce.py" "$t" "$det" stage "$st" || return 1
            done
        done
        say "$t deleting uncal and Stage 1-2 output (Stage 3 done for $dets)"
        rm -rf "$R/$t/uncal"
        for det in ${dets//+/ }; do rm -rf "$R/$t/$det/Stage1" "$R/$t/$det/Stage2"; done
        if [ -e "$R/$t/uncal" ]; then
            say "$t FAILED: uncal folder still on disk after the delete"
            echo "uncal not deleted" > "$M/$t.failed"
            return 1
        fi
        touch "$M/$t.staged"
    fi
    for det in ${dets//+/ }; do
        for v in sci pub; do
            step "$t" "${det}_stage4_$v" 1h "$PY" -E -s "$D/reduce.py" "$t" "$det" s4 "$v" || return 1
        done
    done
    step "$t" white_fit 2h "$PY" -E -s "$D/white_fit.py" "$t" || return 1
    for v in sci pub; do
        step "$t" "stage5_$v" 10h "$PY" -E -s "$D/reduce.py" "$t" s5 "$v" || return 1
    done
    local n0=0
    [ -e "$R/$t/logs/compare.log" ] && n0=$(wc -l < "$R/$t/logs/compare.log")
    local rc=0
    step "$t" compare 30m "$PY" -E -s "$D/compare.py" "$t" || rc=1
    # This run's lines only (the log is appended to); one line per detector, then PASS or FAIL, also on a failure
    tail -n +$((n0 + 1)) "$R/$t/logs/compare.log" | grep -E '^([a-z0-9]+ \{|PASS|FAIL)' | sed "s/^/    $t /" >> "$LOG"
    [ "$rc" -eq 0 ] || return 1
    step "$t" extra_errors 10m "$PY" -E -s "$D/extra_errors.py" "$t" || return 1
    date '+%F %T' > "$M/$t.done"
}

lane() {
    local CPUS=$1 t picked gb
    while true; do
        picked=""
        for t in "${TARGETS[@]}"; do
            finished "$t" && continue
            [ -e "$M/$t.downloaded" ] || continue
            if mkdir "$M/$t.claimed" 2>/dev/null; then picked=$t; break; fi
        done
        if [ -z "$picked" ]; then
            [ -e "$M/_downloads_finished" ] && { say "lane $CPUS: nothing left, lane end"; return 0; }
            sleep "$POLL_S"
            continue
        fi
        gb=$(free_gb)
        if [ -z "$gb" ] || [ "$gb" -lt $MIN_FREE_GB ]; then
            say "lane $CPUS STOP: home quota free '${gb}' GiB is below $MIN_FREE_GB GiB; $picked left claimed, not started"
            return 1
        fi
        say "$picked taken by lane $CPUS (home quota free $gb GiB)"
        if process "$picked"; then say "$picked DONE"; else say "$picked FAILED, lane moves on"; fi
    done
}

# Markers from an earlier queue run: keep .done, clear the rest (a download resumes from the files on disk; a
# target whose Stage 3 is kept and uncal deleted resumes at Stage 4).
for t in "${TARGETS[@]}"; do
    [ -e "$M/$t.done" ] && continue
    rm -rf "$M/$t.failed" "$M/$t.downloaded" "$M/$t.claimed" "$M/$t.staged"
done
rm -f "$M/_downloads_finished"
say "queue start (pid $$), lanes ${LANES[*]}, targets: ${TARGETS[*]}"
download_loop &
for c in "${LANES[@]}"; do lane "$c" & done
wait
say "queue end"
