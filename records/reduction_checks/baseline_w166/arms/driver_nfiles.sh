#!/bin/bash
# WASP-166b from raw data through a copy of the driver (Stages 1-4), with the median frame of Stage 3 made from
# the first file only (nfiles 1, the driver's setting) and from all six files (nfiles 6). Then least-squares
# depths of both. Markers: $T/DRV_DONE or $T/DRV_FAILED. The raw files go where the injection test expects them.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
T=$P/scratch/w166_red
B=$P/records/reduction_checks/baseline_w166
I=$P/scratch/raw_injection
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
t=WASP-166b
RAW=$I/full/$t/raw
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
LOG=$T/drv.log
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
fail() { say "$1 FAILED"; date '+%F %T' > "$T/DRV_FAILED"; exit 1; }
step() {  # step NAME CPUS LOGFILE COMMAND...
    local name=$1 cpus=$2 log=$3 t0=$SECONDS
    shift 3
    if timeout 90m taskset -c "$cpus" "$@" >> "$log" 2>&1; then say "$name ok ($(( SECONDS - t0 )) s)"
    else say "$name FAILED"; return 1; fi
}

tree() {  # tree NAME NFILES NCPU: a copy of the driver with nfiles and ncpu set, and its product folder
    local D=$T/$1/code/reduction_pipeline R=$T/$1/data/inhouse_reductions/$t
    mkdir -p "$D" "$R/logs" "$R/nrs1" "$T/$1/records/published_spectra" || return 1
    cp -r "$P/code/reduction_pipeline/." "$D/" || return 1
    ln -sfn "$P/records/published_spectra/pass_bar_references" "$T/$1/records/published_spectra/pass_bar_references"
    [ "$(grep -c '^nfiles          1 ' "$D/templates/S3.ecf")" = 1 ] || { say "$1: no single nfiles line"; return 1; }
    sed -i "s|^nfiles          1 |nfiles          $2 |" "$D/templates/S3.ecf"
    [ "$(grep -c '^ncpu = 18 ' "$D/targets.toml")" = 1 ] || { say "$1: no single ncpu line"; return 1; }
    sed -i "s|^ncpu = 18 |ncpu = $3 |" "$D/targets.toml"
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

rm -f "$T/DRV_DONE" "$T/DRV_FAILED"
say "start (pid $$)"
mkdir -p "$I/full"
step "raw download and injection tables" 20-23 "$T/drv_prepare.log" /bin/bash "$I/run_full.sh" prepare "$t" || fail prepare
n=$(find "$RAW" -name '*_nrs1_uncal.fits' | wc -l)
[ "$n" = 6 ] || fail "raw files: $n, not 6"

tree drv_nf1 1 18 || fail tree
tree drv_nf6 6 9 || fail tree
R1=$T/drv_nf1/data/inhouse_reductions/$t
R6=$T/drv_nf6/data/inhouse_reductions/$t
mkdir -p "$R1/uncal"
for f in "$RAW"/*_nrs1_uncal.fits; do ln -sfn "$f" "$R1/uncal/$(basename "$f")"; done
ours drv_nf1 20-37 1 2 || fail "stages 1-2"
sed -i 's|^ncpu = 18 |ncpu = 9 |' "$T/drv_nf1/code/reduction_pipeline/targets.toml"
ln -sfn "$R1/nrs1/Stage2" "$R6/nrs1/Stage2"

( ours drv_nf1 20-28 3 4 ) &
a=$!
( ours drv_nf6 29-37 3 4 ) &
b=$!
wait $a || fail drv_nf1
wait $b || fail drv_nf6

mkdir -p "$T/results"
LD=$(find "$P/data/inhouse_reductions/$t/nrs1/Stage4_pub" -name '*LCData.h5' | head -1)
PUB=$P/records/published_spectra/pass_bar_references/$t/G395M_0p018um.csv
cd "$B" || fail cd
for arm in drv_nf1 drv_nf6; do
    lc=$(find -L "$T/$arm" -path '*Stage4*' -name '*LCData.h5' | head -1)
    [ -n "$lc" ] || fail "$arm: no light curves"
    step "$arm depths" 20-28 "$T/results/$arm.log" "$PY" -E -s "$B/arm_depths.py" "$lc" "$LD" "$PUB" "$T/results/$arm.csv" 9 || fail "$arm depths"
done
date '+%F %T' > "$T/DRV_DONE"
say "end"
