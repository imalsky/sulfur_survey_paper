#!/bin/bash
# Waits (bounded, 3 h) for STAGE1_DONE, then runs the Stage 2-3 variants, three at a time on cores 56-58.
set -uo pipefail
S=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/flat_offsets/soss
FZ=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/860b015/code/reduction_pipeline
PY=/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1293.pmap TMPDIR=/home/imalsky/tmp
guard() { u=$(quota -s 2>/dev/null | awk '/sda1/{print $2}' | tr -d 'G'); free=$((500 - u)); echo "$(date +%T) free ${free}G"; [ "$free" -lt 40 ] && { echo GUARD; touch $S/S23_FAILED; exit 2; }; return 0; }
for i in $(seq 1 360); do [ -e $S/STAGE1_DONE ] && break; [ -e $S/STAGE1_FAILED ] && { echo "stage 1 failed"; exit 1; }; sleep 30; done
[ -e $S/STAGE1_DONE ] || { echo "timeout"; exit 1; }
taskset -c 56 $PY -E -s $S/scales.py > $S/logs/scales.log 2>&1 || { touch $S/S23_FAILED; exit 1; }
/home/imalsky/VULCAN_Project/.venv/bin/python -I $S/make_variants.py > $S/logs/make_variants.log 2>&1 || { touch $S/S23_FAILED; exit 1; }
setup() {  # work dir with Stage 1 links and a PHOENIX copy
  W=$S/var/$1; mkdir -p $W/pipeline_outputs_directory/Stage1 $W/pipeline_outputs_directory/Stage3
  for f in $S/rerun/pipeline_outputs_directory/Stage1/*gainscalestep.fits; do ln -sfn $f $W/pipeline_outputs_directory/Stage1/; done
  cp -r /home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_SOSS/exotedrf/secondpass/pipeline_outputs_directory/Stage3/phoenix_models $W/pipeline_outputs_directory/Stage3/
}
one() {  # name core: part 2 then part 3; delete the Stage 2 cube unless it is V0's
  n=$1; c=$2; W=$S/var/$n
  guard
  taskset -c $c $PY -E -s $FZ/soss_stage123.py part $S/$n.yaml 2 $W > $S/logs/${n}_2.log 2>&1 && \
  taskset -c $c $PY -E -s $FZ/soss_stage123.py part $S/$n.yaml 3 $W > $S/logs/${n}_3.log 2>&1 && touch $S/var/$n.DONE || touch $S/var/$n.FAILED
  [ "$n" != V0_control ] && rm -f $W/pipeline_outputs_directory/Stage2/*badpixstep.fits
  return 0
}
mkdir -p $S/var
for n in V0_control V1_ers_region V2_ers_order V3_no_int_oof V6_scale_x1.0107 V7_scale_0.909; do setup $n; done
one V0_control 56 & one V1_ers_region 57 & one V3_no_int_oof 58 & wait
# box 25 on V0's Stage 2
W=$S/var/V4_box25; mkdir -p $W/pipeline_outputs_directory/Stage2 $W/pipeline_outputs_directory/Stage3
cp -r /home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_SOSS/exotedrf/secondpass/pipeline_outputs_directory/Stage3/phoenix_models $W/pipeline_outputs_directory/Stage3/
for f in $S/var/V0_control/pipeline_outputs_directory/Stage2/*badpixstep.fits; do ln -sfn $f $W/pipeline_outputs_directory/Stage2/; done
(taskset -c 59 $PY -E -s $FZ/soss_stage123.py part $S/V4_box25.yaml 3 $W > $S/logs/V4_box25_3.log 2>&1 && touch $S/var/V4_box25.DONE || touch $S/var/V4_box25.FAILED) &
one V2_ers_order 56 & one V6_scale_x1.0107 57 & one V7_scale_0.909 58 & wait
touch $S/S23_DONE
