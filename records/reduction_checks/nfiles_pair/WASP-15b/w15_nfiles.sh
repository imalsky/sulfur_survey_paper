#!/bin/bash
# WASP-15b (G395H, both detectors) from raw data through a copy of the driver, with the median frame of Stage 3
# from the first file only (nfiles 1, the driver's setting) and from all three files. Then least-squares depths
# of both and their difference. Usage: w15_nfiles.sh DET CPUS_A CPUS_B   (CPUS_A and CPUS_B: 9 CPUs each)
# Markers: $T/<det>_DONE or <det>_FAILED.
set -u
det=$1 CA=$2 CB=$3
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
T=$P/scratch/nfiles_w15
RAW=$P/scratch/raw_injection/full/WASP-15b/raw
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
t=WASP-15b
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p "$T"
LOG=$T/$det.log
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
fail() { say "$1 FAILED"; date '+%F %T' > "$T/${det}_FAILED"; exit 1; }
step() {  # step NAME CPUS LOGFILE COMMAND...
    local name=$1 cpus=$2 log=$3 t0=$SECONDS
    shift 3
    if timeout 90m taskset -c "$cpus" "$@" >> "$log" 2>&1; then say "$name ok ($(( SECONDS - t0 )) s)"
    else say "$name FAILED"; return 1; fi
}
tree() {  # tree NAME NFILES NCPU
    local D=$T/$1/code/reduction_pipeline R=$T/$1/data/inhouse_reductions/$t
    mkdir -p "$D" "$R/logs" "$R/$det" "$T/$1/records/published_spectra" || return 1
    cp -r "$P/code/reduction_pipeline/." "$D/" || return 1
    ln -sfn "$P/records/published_spectra/pass_bar_references" "$T/$1/records/published_spectra/pass_bar_references"
    [ "$(grep -c '^nfiles          1 ' "$D/templates/S3.ecf")" = 1 ] || { say "$1: no single nfiles line"; return 1; }
    sed -i "s|^nfiles          1 |nfiles          $2 |" "$D/templates/S3.ecf"
    [ "$(grep -c '^ncpu = 18 ' "$D/targets.toml")" = 1 ] || { say "$1: no single ncpu line"; return 1; }
    sed -i "s|^ncpu = 18 |ncpu = $3 |" "$D/targets.toml"
    say "$1: $(grep -n '^nfiles' "$D/templates/S3.ecf" | cut -c1-30) $(grep -n '^ncpu' "$D/targets.toml" | cut -c1-20)"
}
ours() {  # ours NAME CPUS STAGE...
    local name=$1 cpus=$2 D=$T/$1/code/reduction_pipeline R=$T/$1/data/inhouse_reductions/$t s
    shift 2
    for s in "$@"; do
        if [ "$s" = 4 ]; then
            step "$name s4" "$cpus" "$R/logs/s4.log" "$PY" -E -s "$D/reduce.py" "$t" "$det" s4 pub || return 1
        else
            step "$name s$s" "$cpus" "$R/logs/s$s.log" "$PY" -E -s "$D/reduce.py" "$t" "$det" stage "$s" || return 1
        fi
    done
}

rm -f "$T/${det}_DONE" "$T/${det}_FAILED"
say "start (pid $$)"
n=$(find "$RAW" -name "*_${det}_uncal.fits" | wc -l)
[ "$n" = 3 ] || fail "raw files: $n, not 3"
A=${det}_nf1 B=${det}_nf3
tree "$A" 1 18 || fail tree
tree "$B" 3 9 || fail tree
RA=$T/$A/data/inhouse_reductions/$t
RB=$T/$B/data/inhouse_reductions/$t
mkdir -p "$RA/uncal"
for f in "$RAW"/*_"${det}"_uncal.fits; do ln -sfn "$f" "$RA/uncal/$(basename "$f")"; done
ours "$A" "$CA,$CB" 1 2 || fail "stages 1-2"
sed -i 's|^ncpu = 18 |ncpu = 9 |' "$T/$A/code/reduction_pipeline/targets.toml"
ln -sfn "$RA/$det/Stage2" "$RB/$det/Stage2"
( ours "$A" "$CA" 3 4 ) &
a=$!
( ours "$B" "$CB" 3 4 ) &
b=$!
wait $a || fail "$A"
wait $b || fail "$B"
la=$(find -L "$RA/$det" -path '*Stage4_pub*' -name '*LCData.h5' | head -1)
lb=$(find -L "$RB/$det" -path '*Stage4_pub*' -name '*LCData.h5' | head -1)
[ -n "$la" ] && [ -n "$lb" ] || fail "no light curves"
step "depths" "$CA" "$T/${det}_pair.log" "$PY" -E -s "$P/records/reduction_checks/nfiles_pair/pair_depths.py" \
    "$la" "$lb" "$P/data/inhouse_reductions/$t/orbit.json" "$det" 3.7521 "$T/${det}_pair.csv" 9 || fail depths
# the first-file arm against the production light curves: a repeat test
lp=$(find "$P/data/inhouse_reductions/$t/$det/Stage4_pub" -name '*LCData.h5' | head -1)
step "repeat" "$CA" "$T/${det}_repeat.log" "$PY" -E -s "$P/records/reduction_checks/nfiles_pair/pair_depths.py" \
    "$la" "$lp" "$P/data/inhouse_reductions/$t/orbit.json" "$det" 3.7521 "$T/${det}_repeat.csv" 9 || fail repeat
date '+%F %T' > "$T/${det}_DONE"
say "end"
