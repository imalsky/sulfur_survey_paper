#!/bin/bash
# Finish a run_full.sh variant whose Stages 1-2 are done: Stage 3 to Stage 5 on the science grid.
#   run_resume.sh TARGET VARIANT CPUS      (single-detector targets only)
set -Eeuo pipefail
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
T=$P/scratch/raw_injection
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
t=$1 v=$2 CPUS=$3 det=nrs1
V=$T/full/$t/$v
D=$V/tree/code/reduction_pipeline
R=$V/tree/data/inhouse_reductions/$t
LOG=$V/run.log
trap 'date "+%F %T" > "$V/FAILED"' ERR
ncpu=$(env -u OMP_NUM_THREADS taskset -c "$CPUS" nproc)
sed -i "s/^ncpu = [0-9]*/ncpu = $ncpu/" "$D/targets.toml"
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
run() { taskset -c "$CPUS" "$PY" -E -s "$@" >> "$LOG" 2>&1; }
say "resume at stage 3 with ncpu $ncpu"
[ ! -e "$R/$det/Stage3" ] || { echo "a Stage3 folder exists in $R/$det: remove it first" >&2; exit 2; }
cd "$D"
run "$D/reduce.py" "$t" "$det" stage 3; say "$det stage 3 done"
rm -rf "$R/$det/Stage1" "$R/$det/Stage2"
rm -f "$R/uncal/"*_${det}_uncal.fits
run "$D/reduce.py" "$t" "$det" s4 sci; say "$det s4 done"
run "$D/white_fit.py" "$t"; say "white fit done"
run "$D/reduce.py" "$t" s5 sci; say "s5 done"
date '+%F %T' > "$V/DONE"
