#!/bin/bash
# WASP-39b SOSS second pass, Stage 1 only (parts 1a, 1b), production yaml and frozen code 860b015; keeps gainscalestep.
set -euo pipefail
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/flat_offsets/soss
FZ=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/860b015/code/reduction_pipeline
PY=/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1293.pmap
export TMPDIR=/home/imalsky/tmp
guard() { u=$(quota -s 2>/dev/null | awk '/sda1/{print $2}' | tr -d 'G'); free=$((500 - u)); echo "$(date) free ${free}G"; if [ "$free" -lt 40 ]; then echo "QUOTA GUARD STOP"; touch $H/STAGE1_FAILED; exit 2; fi; }
trap 'touch $H/STAGE1_FAILED' ERR
cd $H
guard
taskset -c 56 $PY -E -s $FZ/soss_stage123.py part $H/production_secondpass.yaml 1a $H/rerun > $H/logs/1a.log 2>&1
guard
k=0; pids=()
for j in $(ls $H/rerun/pipeline_outputs_directory/Stage1/*jump.fits); do
  taskset -c $((56+k)) $PY -E -s $FZ/soss_stage123.py part $H/production_secondpass.yaml 1b $H/rerun --jump $j > $H/logs/1b_$k.log 2>&1 &
  pids+=($!); k=$((k+1))
done
for p in "${pids[@]}"; do wait $p; done
rm -f $H/rerun/pipeline_outputs_directory/Stage1/*jump.fits
guard
touch $H/STAGE1_DONE
