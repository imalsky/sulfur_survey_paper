#!/bin/bash
# HAT-P-30b 3838/5 from raw data on the tracked driver (base), then one changed setting per tree, to measure how
# much each disputed setting moves the spectrum (register test set 1). Writes <name>/DONE or FAILED, then ALL_DONE.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
T=$P/scratch/h30_set1
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
t=HAT-P-30b
UNCAL=$P/data/inhouse_reductions/$t/uncal
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
LOG=$T/run.log
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
step() {  # step CPUS THREADS NAME LABEL TIMEOUT ARGS...
    local cpus=$1 threads=$2 name=$3 label=$4 lim=$5 t0=$SECONDS rc
    shift 5
    OMP_NUM_THREADS=$threads MKL_NUM_THREADS=$threads OPENBLAS_NUM_THREADS=$threads NUMEXPR_NUM_THREADS=$threads \
        timeout "$lim" taskset -c "$cpus" "$PY" "$@" >> "$T/$name/data/inhouse_reductions/$t/logs/$label.log" 2>&1
    rc=$?
    say "$name $label rc=$rc ($(( SECONDS - t0 )) s)"
    return $rc
}
one() {  # one CPUS NAME FROM_STAGE DETS: DETS are the detectors the change touches (nrs1+nrs2 or nrs2)
    local cpus=$1 name=$2 from=$3 dets=$4 D=$T/$2/code/reduction_pipeline R=$T/$2/data/inhouse_reductions/$t
    local B=$T/base/data/inhouse_reductions/$t det st k v
    mkdir -p "$D" "$R/logs" || return 1
    cp -r "$P/code/reduction_pipeline/." "$D/" || return 1
    "$PY" -I "$T/apply.py" "$D" "$name" || return 1
    ln -sfn "$UNCAL" "$R/uncal" || return 1
    for det in nrs1 nrs2; do
        mkdir -p "$R/$det" || return 1
        if [[ "+$dets+" != *"+$det+"* ]]; then
            ln -sfn "$B/$det/Stage3" "$R/$det/Stage3" || return 1
            continue
        fi
        for k in 1 2 3; do
            if [ $k -lt "$from" ]; then ln -sfn "$B/$det/Stage$k" "$R/$det/Stage$k" || return 1; fi
        done
        for st in 1 2 3; do
            [ $st -ge "$from" ] || continue
            step "$cpus" 10 "$name" "${det}_stage$st" 3h -E -s "$D/reduce.py" $t $det stage $st || return 1
        done
        if [ "$name" != base ]; then  # base keeps Stages 1-2 for the trees that start later
            for k in 1 2; do [ -L "$R/$det/Stage$k" ] || rm -rf "$R/$det/Stage$k"; done
        fi
    done
    return 0
}
fit() {  # fit CPUS NAME: Stages 4-5 and the comparison
    local cpus=$1 name=$2 D=$T/$2/code/reduction_pipeline R=$T/$2/data/inhouse_reductions/$t det v
    for det in nrs1 nrs2; do for v in sci pub; do
        step "$cpus" 1 "$name" "${det}_stage4_$v" 1h -E -s "$D/reduce.py" $t $det s4 $v || return 1
    done; done
    step "$cpus" 1 "$name" white_fit 2h -E -s "$D/white_fit.py" $t || return 1
    for v in sci pub; do step "$cpus" 1 "$name" "stage5_$v" 4h -E -s "$D/reduce.py" $t s5 $v || return 1; done
    step "$cpus" 1 "$name" compare 30m -E -s "$D/compare.py" $t
    [ -e "$R/compare.json" ]
}
whole() {  # whole CPUS NAME FROM DETS
    rm -rf "${T:?}/$2"
    if one "$@" && fit "$1" "$2"; then date '+%F %T' > "$T/$2/DONE"; else mkdir -p "$T/$2"; date '+%F %T' > "$T/$2/FAILED"; say "$2 FAILED"; fi
}
lane() {  # lane CPUS "NAME:FROM:DETS"...
    local cpus=$1 item
    shift
    for item in "$@"; do
        IFS=: read -r name from dets <<< "$item"
        if [ "$name" = base ]; then  # its Stages 1-3 are done: fit only, and keep the tree
            if fit "$cpus" base; then date '+%F %T' > "$T/base/DONE"; else date '+%F %T' > "$T/base/FAILED"; say "base FAILED"; fi
        else
            whole "$cpus" "$name" "$from" "$dets"
        fi
    done
}
rm -f "$T/ALL_DONE"
say "start (pid $$), driver $(git -C "$P" rev-parse --short HEAD), home free $(quota 2>/dev/null | tail -1 | awk '{printf "%d", ($4 - $2) / 1048576}') GiB"
[ -d "$UNCAL" ] || { say "FAILED: no raw data at $UNCAL"; exit 1; }
rm -rf "${T:?}/base"
if one 28-67 base 1 nrs1+nrs2; then say "base Stage 3 done"; else say "FAILED: base"; date '+%F %T' > "$T/base/FAILED"; exit 1; fi
lane 28-47 base:0:none expand8:1:nrs1+nrs2 skipsat:1:nrs2 slity:2:nrs1+nrs2 ywin:3:nrs1+nrs2 med3:3:nrs1+nrs2 &
lane 48-67 p3s1:1:nrs1+nrs2 ignlow:1:nrs2 bgstd:3:nrs2 gainonly:3:nrs1+nrs2 minmu:4:nrs1+nrs2 &
wait
B=$T/base/data/inhouse_reductions/$t
rm -rf "$B/nrs1/Stage1" "$B/nrs2/Stage1" "$B/nrs1/Stage2" "$B/nrs2/Stage2"
date '+%F %T' > "$T/ALL_DONE"
say "end"
