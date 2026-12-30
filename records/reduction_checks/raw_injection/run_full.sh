#!/bin/bash
# End-to-end injection test of the reduction driver on one visit. Each variant reduces in its own copy of
# code/reduction_pipeline (its tree), the way scratch/w166_mayo/run.sh copies it, so the running queue is not touched.
# The scripts run from beside this file; scratch/raw_injection is only the work folder.
#   run_full.sh prepare TARGET                  download the uncal files once, CRDS references, input tables
#   run_full.sh reduce TARGET VARIANT CPUS      inject (not orig), Stages 1-5 on the science grid, export, compare
#   run_full.sh resume TARGET VARIANT CPUS      finish a reduce that stopped before Stage 5: a detector restarts at
#                                               Stage 3 when its Stage 2 is complete, at Stage 1 when it has no
#                                               Stage 1-2 output and all its uncal files
#   run_full.sh origorbit TARGET VARIANT CPUS   refit Stage 5 of an injected variant with the orig run's orbit
# VARIANT: orig, flat200, flat1000 or structured; CPUS e.g. 40-57.
# Into <W>/<VARIANT>/: spectrum_<det>.csv (the driver's write_science) and orbit.json of the run; for an injected
# variant compare_<det>.csv and compare_<det>.log (compare_injection.py against orig's spectrum, which must exist
# by then). origorbit writes spectrum_<det>_origorbit.csv, compare_<det>_origorbit.csv and .log.
# Markers: DONE or FAILED (reduce, resume), ORIGORBIT_DONE or ORIGORBIT_FAILED; FAILED also when a limit is missed.
set -Eeuo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
T=$P/scratch/raw_injection
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mode=$1 t=$2
case $t in
    WASP-166b) prog=2062 obs=3 dets=nrs1 period=5.44354215 ;;
    WASP-15b) prog=3838 obs=4 dets=nrs1+nrs2 period=3.7521 ;;
    *) echo "unknown target $t" >&2; exit 2 ;;
esac
W=$T/full/$t
RAW=$W/raw
SRC=$P/data/inhouse_reductions/$t
newest() { find "$1" -name "$2" -printf '%T@ %p\n' | sort -n | tail -1 | cut -d' ' -f2; }

if [ "$mode" = prepare ]; then
    mkdir -p "$RAW" "$W/tables"
    for i in 1 2 3 4; do
        (cd "$P/code/reduction_pipeline" && "$PY" -E -s query_mast.py $prog $obs "$RAW" download $dets) && break
        [ $i = 4 ] && exit 1
    done
    for det in ${dets//+/ }; do
        f=$(ls "$RAW"/*_${det}_uncal.fits | head -1)
        "$PY" -E -s "$HERE/cut_uncal.py" refs "$f" > "$W/tables/refs_$det.txt" 2>&1
        "$PY" -E -s "$HERE/make_tables.py" "$W/tables/$det" G395 "$(newest "$SRC/$det/Stage4_sci" 'S4_*_LCData.h5')"
    done
    exit 0
fi

v=$3 CPUS=$4
case $mode in reduce|resume) mark= sfx= ;; origorbit) mark=ORIGORBIT_ sfx=_origorbit ;;
    *) echo "unknown mode $mode" >&2; exit 2 ;; esac
case $v in
    orig) tab= ;;
    flat200) tab=flat_200ppm.csv ;;
    flat1000) tab=flat_1000ppm.csv ;;
    structured) tab=structured.csv ;;
    *) echo "unknown variant $v" >&2; exit 2 ;;
esac
V=$W/$v
TREE=$V/tree
D=$TREE/code/reduction_pipeline
R=$TREE/data/inhouse_reductions/$t
LOG=$V/run.log
refuse() { echo "$*" >&2; exit 2; }  # before the start: no marker changes
# what each mode relies on; resume lists the detectors whose Stage 3 it runs
case $mode in
    reduce) [ ! -e "$TREE" ] || refuse "$TREE exists: remove it, or use resume" ;;
    resume)
        [ -d "$D" ] || refuse "no tree at $TREE: use reduce"
        todo=
        for det in ${dets//+/ }; do
            [ -z "$(find "$R/$det" -maxdepth 1 -name 'Stage5_*')" ] ||
                refuse "$R/$det holds Stage 5 output: move it aside"
            [ -d "$R/$det/Stage4_sci" ] && [ -n "$(newest "$R/$det/Stage4_sci" 'S4_*_LCData.h5')" ] && continue
            [ ! -e "$R/$det/Stage3" ] || refuse "$R/$det/Stage3 exists with no Stage 4 light curves: move it aside"
            n_raw=$(find "$RAW" -name "*_${det}_uncal.fits" | wc -l)
            n_s2=0; [ ! -d "$R/$det/Stage2" ] || n_s2=$(find "$R/$det/Stage2" -name '*calints.fits' | wc -l)
            n_in=$(find "$R/uncal" -name "*_${det}_uncal.fits" | wc -l)
            if [ "$n_s2" = "$n_raw" ]; then
                todo="$todo $det:3"
            elif [ ! -e "$R/$det/Stage1" ] && [ ! -e "$R/$det/Stage2" ] && [ "$n_in" = "$n_raw" ]; then
                todo="$todo $det:1"
            else
                refuse "$det: $n_s2 Stage 2 and $n_in uncal files for $n_raw raw segments: move Stage1 and Stage2 aside"
            fi
        done ;;
    origorbit)
        [ "$v" != orig ] || refuse "origorbit refits an injected variant"
        [ -d "$D" ] || refuse "no tree at $TREE"
        [ -f "$W/orig/orbit.json" ] || refuse "no orbit of the orig run at $W/orig/orbit.json"
        for det in ${dets//+/ }; do
            [ -f "$V/spectrum_$det.csv" ] || refuse "no $V/spectrum_$det.csv: finish the variant's own fit first"
        done ;;
esac
mkdir -p "$V"
rm -f "$V/${mark}DONE" "$V/${mark}FAILED"
# a new reduce or refit makes the variant's earlier products stale
case $mode in
    reduce) rm -f "$V"/spectrum_*.csv "$V"/compare_* "$V/orbit.json" "$V"/ORIGORBIT_* ;;
    origorbit) rm -f "$V"/*_origorbit.* ;;
esac
trap 'date "+%F %T" > "$V/${mark}FAILED"' ERR
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
fail() { say "$*"; echo "$*" >&2; date '+%F %T' > "$V/${mark}FAILED"; exit 2; }
run() { taskset -c "$CPUS" "$PY" -E -s "$@" >> "$LOG" 2>&1; }
# nproc obeys OMP_NUM_THREADS, which is 1 here: count the CPUs of the mask without it
set_ncpu() { sed -i "s/^ncpu = [0-9]*/ncpu = $(env -u OMP_NUM_THREADS taskset -c "$CPUS" nproc)/" "$D/targets.toml"; }
stage3_on() {  # stage3_on DET: Stage 3, drop Stages 1-2 and the uncal files, Stage 4 on the science grid
    run "$D/reduce.py" "$t" "$1" stage 3; say "$1 stage 3 done"
    rm -rf "$R/$1/Stage1" "$R/$1/Stage2"
    rm -f "$R/uncal/"*_${1}_uncal.fits
    run "$D/reduce.py" "$t" "$1" s4 sci; say "$1 s4 done"
}
EXPORT='import sys
import compare, reduce
t, det = sys.argv[1:3]
s = reduce.load_settings(t, det)
print(compare.write_science(t, reduce.topdir_of(t), det, s["grating"], s["nwalkers"], s["nsteps"] - s["nburn"]))'
finish() {  # export each detector's science spectrum, then compare an injected variant with orig
    local det name rec bad=0
    [ -n "$sfx" ] || cp "$R/orbit.json" "$V/orbit.json"
    for det in ${dets//+/ }; do
        name=$(cd "$D" && taskset -c "$CPUS" "$PY" -E -s -c "$EXPORT" "$t" "$det" 2>> "$LOG")
        cp "$R/spectrum/$name" "$V/spectrum_$det$sfx.csv"
    done
    say "spectra exported"
    [ "$v" != orig ] || return 0
    for det in ${dets//+/ }; do
        [ -f "$W/orig/DONE" ] && [ -f "$W/orig/spectrum_$det.csv" ] ||
            fail "no $W/orig/DONE or spectrum_$det.csv: finish the orig variant, then compare by hand"
        rec=$(newest "$R/$det/Stage3" STAGE3_COMPLETE)
        taskset -c "$CPUS" "$PY" -E -s "$HERE/compare_injection.py" "$W/orig/spectrum_$det.csv" \
            "$V/spectrum_$det$sfx.csv" "$W/tables/$det/$tab" "$(newest "$(dirname "$rec")" 'S3_*_SpecData.h5')" \
            "$rec" "$V/compare_$det$sfx.csv" > "$V/compare_$det$sfx.log" 2>&1 || bad=1
    done
    [ $bad = 0 ] || fail "a limit is missed: see $V/compare_*$sfx.log"
    say "compared"
}

if [ "$mode" = reduce ]; then
    mkdir -p "$D" "$R/uncal" "$R/logs" "$TREE/records/published_spectra"
    cp -r "$P/code/reduction_pipeline/." "$D/"
    set_ncpu
    ln -sfn "$P/records/published_spectra/pass_bar_references" "$TREE/records/published_spectra/pass_bar_references"
    for det in ${dets//+/ }; do
        ref() { grep "^$1 " "$W/tables/refs_$det.txt" | cut -d' ' -f2; }
        s3=$(newest "$SRC/$det/Stage3" 'S3_*_SpecData.h5')
        for f in "$RAW"/*_${det}_uncal.fits; do
            out=$R/uncal/$(basename "$f")
            if [ $v = orig ]; then ln -sfn "$f" "$out"; continue; fi
            run "$HERE/inject_uncal.py" "$f" "$out" --depth-table "$W/tables/$det/$tab" \
                --ld-table "$W/tables/$det/ld_quad.csv" --specdata "$s3" --orbit "$SRC/orbit.json" --detector $det \
                --period $period --superbias "$(ref superbias)" --linearity "$(ref linearity)" \
                --saturation "$(ref saturation)" --seed 2062
        done
    done
    say "uncal ready"
    cd "$D"
    for det in ${dets//+/ }; do
        for st in 1 2; do run "$D/reduce.py" "$t" "$det" stage $st; say "$det stage $st done"; done
        stage3_on $det
    done
elif [ "$mode" = resume ]; then
    set_ncpu
    say "resume from stage (detector:stage)${todo:- none}"
    cd "$D"
    for item in $todo; do
        det=${item%:*}
        if [ "${item#*:}" = 1 ]; then
            for st in 1 2; do run "$D/reduce.py" "$t" "$det" stage $st; say "$det stage $st done"; done
        fi
        stage3_on $det
    done
else
    set_ncpu
    # reduce.py refuses to fit Stage 5 over earlier Stage 5 output: move it, the orbit and the spectra aside
    old=$R/superseded_$(date +%Y%m%d_%H%M%S)
    mkdir -p "$old"
    mv "$R/orbit.json" "$R/spectrum" "$old/"
    for det in ${dets//+/ }; do mkdir -p "$old/$det"; mv "$R/$det/Stage5_sci" "$old/$det/"; done
    cp "$W/orig/orbit.json" "$R/orbit.json"
    say "Stage 5 with the orig orbit; the earlier products are in $old"
    cd "$D"
    run "$D/reduce.py" "$t" s5 sci
    finish
    date '+%F %T' > "$V/${mark}DONE"
    exit 0
fi
run "$D/white_fit.py" "$t"; say "white fit done"
run "$D/reduce.py" "$t" s5 sci; say "s5 done"
finish
date '+%F %T' > "$V/DONE"
