#!/bin/bash
# Run one sandbox variant (setup.sh) through Stages 1-4 (pub grid) with the driver as the queue runs it (same
# environment and ncpu 18), on the CPUs given. A Stage-3-only variant (hw4, bga, bgb, bgmed) links ctrl's Stage 2
# run folder (dyrek_s13: dyrek_s1's) and starts at Stage 3. Stage 1 rateints are deleted after Stage 2; a variant's own Stage 2 calints are
# deleted after Stage 3 (ctrl keeps its Stage 2 for the Stage-3-only variants). Writes <root>/DONE or <root>/FAILED.
# usage: run_variant.sh VARIANT CPULIST
set -uo pipefail
v=$1; CPUS=$2
PAPER=/home/imalsky/VULCAN_Project/sulfur_survey_paper
S=$PAPER/scratch/par/w107_miri_s13
HERE=$PAPER/records/reduction_checks/miri_pass_bar_traces/wasp107b/stage13
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
root=$S/$v; D=$root/code/reduction_pipeline; top=$root/data/inhouse_reductions/WASP-107b_MIRI_LRS
T=WASP-107b_MIRI_LRS; det=mirimage
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export TMPDIR=/home/imalsky/tmp MPLBACKEND=Agg
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2
rm -f "$root/DONE" "$root/FAILED"
log=$root/run.log
fail() { echo "FAILED at $1 $(date)" | tee -a "$log"; date > "$root/FAILED"; exit 1; }
step() {  # name, command...
  local name=$1; shift
  echo "== $name start $(date)" >> "$log"
  timeout 5300 taskset -c "$CPUS" "$@" >> "$log" 2>&1 || fail "$name"
  echo "== $name end $(date); quota: $(quota -s 2>/dev/null | awk '/sda1/{print $2}')" >> "$log"
}
cd "$D" || fail cd
$PY -E -s -c "import sys; sys.path.insert(0, '$D'); import reduce; print('PRODUCTS', reduce.PRODUCTS, reduce.topdir_of('$T'))" >> "$log" 2>&1
grep -q "PRODUCTS $S/$v/data/inhouse_reductions" "$log" || fail products_path
case $v in
  hw4|bga|bgb|bgmed|dyrek_s13|dyrek_s13b)
    base=ctrl; case $v in dyrek_s13*) base=dyrek_s1 ;; esac
    c2=$(ls -d "$S"/$base/data/inhouse_reductions/$T/$det/Stage2/S2_* | tail -1)
    [ -d "$c2" ] || fail no_base_stage2
    mkdir -p "$top/$det/Stage2" && ln -sfn "$c2" "$top/$det/Stage2/$(basename "$c2")"
    ;;
  rscd4|dyrek_s1)
    step stage1 $PY -E -s "$HERE/s1_rscd_override.py" "$D" "$T" "$det" ;;
  *)
    step stage1 $PY -E -s "$D/reduce.py" "$T" "$det" stage 1 ;;
esac
case $v in
  hw4|bga|bgb|bgmed|dyrek_s13|dyrek_s13b) ;;
  *)
    step stage2 $PY -E -s "$D/reduce.py" "$T" "$det" stage 2
    find "$top/$det/Stage1" -name "*rateints.fits" -delete ;;
esac
step stage3 $PY -E -s "$D/reduce.py" "$T" "$det" stage 3
case $v in
  ctrl|dyrek_s1|hw4|bga|bgb|bgmed|dyrek_s13|dyrek_s13b) ;;
  *) find "$top/$det/Stage2" -name "*calints.fits" -delete ;;
esac
step s4pub $PY -E -s "$D/reduce.py" "$T" "$det" s4 pub
date > "$root/DONE"
