#!/bin/bash
# Seed repeat of one visit's fits. A copy of the kept tree of an unchanged raw-injection run
# (raw_injection/run_full.sh reduce TARGET orig, whose spectrum is the production one) is fitted again from its
# Stage 4 light curves with SHIFT added to the white-light fit's seed and to every Stage 5 chunk's seed: the
# white-light fit of each detector, then the channels on the science grid.
#   run_seed.sh TARGET DETS SHIFT CPUS      e.g. run_seed.sh WASP-15b nrs1+nrs2 1000 44-61
# Into scratch/seed_repeat/<TARGET>/seed<SHIFT>/: tree/, spectrum_<det>.csv, orbit.json, run.log, DONE or FAILED.
# Compare with seed_scatter.py.
set -Eeuo pipefail
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
t=$1 dets=$2 shift_by=$3 CPUS=$4
SRC=$P/scratch/raw_injection/full/$t/orig
V=$P/scratch/seed_repeat/$t/seed$shift_by
D=$V/tree/code/reduction_pipeline
R=$V/tree/data/inhouse_reductions/$t
LOG=$V/run.log
[ -f "$SRC/DONE" ] || { echo "no finished orig run at $SRC" >&2; exit 2; }
[ ! -e "$V" ] || { echo "$V exists: remove it first" >&2; exit 2; }
mkdir -p "$V"
trap 'date "+%F %T" > "$V/FAILED"' ERR
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
run() { taskset -c "$CPUS" "$PY" -E -s "$@" >> "$LOG" 2>&1; }
cp -r "$SRC/tree" "$V/tree"
# the two seeds of the driver: white_fit.SEED, and 1000 + k for Stage 5 chunk k
sed -i "s/^SEED = 1234$/SEED = $((1234 + shift_by))/" "$D/white_fit.py"
sed -i "s/{1000 + k}\")\$/{$((1000 + shift_by)) + k}\")/" "$D/reduce.py"
grep -q "^SEED = $((1234 + shift_by))\$" "$D/white_fit.py" || { echo "white_fit.py seed line not found" >&2; false; }
grep -q "{$((1000 + shift_by)) + k}" "$D/reduce.py" || { echo "reduce.py seed line not found" >&2; false; }
sed -i "s/^ncpu = [0-9]*/ncpu = $(env -u OMP_NUM_THREADS taskset -c "$CPUS" nproc)/" "$D/targets.toml"
# the driver refuses to fit over earlier output: move the first fit's products aside
old=$R/first_fit
mkdir -p "$old"
mv "$R/orbit.json" "$R/spectrum" "$old/"
for det in ${dets//+/ }; do mkdir -p "$old/$det"; mv "$R/$det/Stage5_white" "$R/$det/Stage5_sci" "$old/$det/"; done
say "seeds shifted by $shift_by; the first fit is in $old"
cd "$D"
run "$D/white_fit.py" "$t"; say "white fit done"
run "$D/reduce.py" "$t" s5 sci; say "s5 done"
cp "$R/orbit.json" "$V/orbit.json"
EXPORT='import sys
import compare, reduce
t, det = sys.argv[1:3]
s = reduce.load_settings(t, det)
print(compare.write_science(t, reduce.topdir_of(t), det, s["grating"], s["nwalkers"], s["nsteps"] - s["nburn"]))'
for det in ${dets//+/ }; do
    name=$(taskset -c "$CPUS" "$PY" -E -s -c "$EXPORT" "$t" "$det" 2>> "$LOG")
    cp "$R/spectrum/$name" "$V/spectrum_$det.csv"
done
say "spectra exported"
date '+%F %T' > "$V/DONE"
