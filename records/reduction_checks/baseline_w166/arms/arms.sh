#!/bin/bash
# WASP-166b red excess: the archive's rate files through the published Stage 2-4 recipe (Mayo et al. 2025) and
# through the survey's Stage 2-4 recipe (a copy of the driver), each with the median frame made from all files
# and from the first file only. Then least-squares depths of every arm. Markers: $T/ARMS_DONE or $T/ARMS_FAILED.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
T=$P/scratch/w166_red
B=$P/records/reduction_checks/baseline_w166
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
t=WASP-166b
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
LOG=$T/arms.log
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
step() {  # step NAME CPUS LOGFILE COMMAND...
    local name=$1 cpus=$2 log=$3 t0=$SECONDS
    shift 3
    if timeout 90m taskset -c "$cpus" "$@" >> "$log" 2>&1; then say "$name ok ($(( SECONDS - t0 )) s)"
    else say "$name FAILED"; return 1; fi
}

mayo() {  # mayo RUN CPUS [KEY=VALUE ...]: Stages 3-4 of the published recipe in $T/RUN
    local run=$1 cpus=$2
    shift 2
    mkdir -p "$T/$run/logs"
    step "$run s3" "$cpus" "$T/$run/logs/s3.log" "$PY" -E -s "$B/run_mayo.py" "$T/$run" 3 shipped "$@" &&
    step "$run s4" "$cpus" "$T/$run/logs/s4.log" "$PY" -E -s "$B/run_mayo.py" "$T/$run" 4 shipped
}

tree() {  # tree NAME NFILES: a copy of the driver with nfiles set, and its product folder
    local D=$T/$1/code/reduction_pipeline R=$T/$1/data/inhouse_reductions/$t
    mkdir -p "$D" "$R/logs" "$R/nrs1" "$T/$1/records/published_spectra" || return 1
    cp -r "$P/code/reduction_pipeline/." "$D/" || return 1
    ln -sfn "$P/records/published_spectra/pass_bar_references" "$T/$1/records/published_spectra/pass_bar_references"
    [ "$(grep -c '^nfiles          1 ' "$D/templates/S3.ecf")" = 1 ] || { say "$1: no single nfiles line"; return 1; }
    sed -i "s|^nfiles          1 |nfiles          $2 |" "$D/templates/S3.ecf"
    [ "$(grep -c '^ncpu = 18 ' "$D/targets.toml")" = 1 ] || { say "$1: no single ncpu line"; return 1; }
    sed -i 's|^ncpu = 18 |ncpu = 4 |' "$D/targets.toml"
    say "$1: $(grep -n '^nfiles' "$D/templates/S3.ecf" | cut -c1-30) $(grep -n '^ncpu' "$D/targets.toml" | cut -c1-20)"
}

ours() {  # ours NAME CPUS STAGE...: driver stages in tree NAME
    local name=$1 cpus=$2 D=$T/$1/code/reduction_pipeline R=$T/$1/data/inhouse_reductions/$t s
    shift 2
    for s in "$@"; do
        if [ "$s" = 4 ]; then
            step "$name s4" "$cpus" "$R/logs/s4.log" "$PY" -E -s "$D/reduce.py" "$t" nrs1 s4 pub || return 1
        else
            step "$name s$s" "$cpus" "$R/logs/s$s.log" "$PY" -E -s "$D/reduce.py" "$t" nrs1 stage "$s" || return 1
        fi
    done
}

rm -f "$T/ARMS_DONE" "$T/ARMS_FAILED"
say "start (pid $$)"
fail() { say "$1 FAILED"; date '+%F %T' > "$T/ARMS_FAILED"; exit 1; }

# Stage 2 of each recipe, from the same six archive rate files
mkdir -p "$T/mast/logs"
tree ours_nf1 1 || fail tree
tree ours_nf6 6 || fail tree
mkdir -p "$T/ours_nf1/data/inhouse_reductions/$t/nrs1/Stage1/S1_archive_rates"
for f in "$T"/mast/Stage1/*_nrs1_rateints.fits; do
    ln -sfn "$f" "$T/ours_nf1/data/inhouse_reductions/$t/nrs1/Stage1/S1_archive_rates/$(basename "$f")"
done
( step "mast s2" 20-23 "$T/mast/logs/s2.log" "$PY" -E -s "$B/run_mayo.py" "$T/mast" 2 shipped ) &
a=$!
( ours ours_nf1 24-27 2 ) &
b=$!
wait $a || fail "mast s2"
wait $b || fail "ours s2"
mkdir -p "$T/mast_nf1"
ln -sfn "$T/mast/Stage2" "$T/mast_nf1/Stage2"
ln -sfn "$T/ours_nf1/data/inhouse_reductions/$t/nrs1/Stage2" "$T/ours_nf6/data/inhouse_reductions/$t/nrs1/Stage2"

# Stages 3-4, two arms at a time
( mayo mast 20-23 ) &
a=$!
( ours ours_nf1 24-27 3 4 ) &
b=$!
wait $a || fail mast
wait $b || fail ours_nf1
( mayo mast_nf1 20-23 nfiles=1 ) &
a=$!
( ours ours_nf6 24-27 3 4 ) &
b=$!
wait $a || fail mast_nf1
wait $b || fail ours_nf6

# Least-squares depths of every arm, with the driver's model limb darkening
mkdir -p "$T/results"
LD=$(find "$P/data/inhouse_reductions/$t/nrs1/Stage4_pub" -name '*LCData.h5' | head -1)
PUB=$P/records/published_spectra/pass_bar_references/$t/G395M_0p018um.csv
cd "$B" || fail cd
for arm in mast mast_nf1 ours_nf1 ours_nf6; do
    lc=$(find -L "$T/$arm" -path '*Stage4*' -name '*LCData.h5' | head -1)
    [ -n "$lc" ] || fail "$arm: no light curves"
    step "$arm depths" 20-27 "$T/results/$arm.log" "$PY" -E -s "$B/arm_depths.py" "$lc" "$LD" "$PUB" "$T/results/$arm.csv" 8 || fail "$arm depths"
done
date '+%F %T' > "$T/ARMS_DONE"
say "end"
