#!/bin/bash
# HD 209458b F444W Stage 3 rungs on the group-level-background calints, two at a time, then Stage 4 (serial) and fits.
set -uo pipefail
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/stage_reruns/hd209
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
cd $H
source /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/stage_reruns/env.sh
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4
C=$H/cal_glbs
run() { $PY s3_run.py "$@" > $H/s3_$1.log 2>&1; echo "$(date +%T) $1 exit $?"; }
echo "$(date +%T) start"
run glbs $C 4 & run glbs_bg13 $C 4 bg_hw=13 & wait
run glbs_ap8 $C 4 spec_hw=8 & run glbs_mt10 $C 4 median_thresh=10 & wait
run glbs_xue $C 4 bg_hw=13 spec_hw=8 median_thresh=10
for l in glbs glbs_bg13 glbs_ap8 glbs_mt10 glbs_xue; do
  r=$(ls -d $H/s3/$l/Stage3/S3_* 2>/dev/null | head -1)
  [ -n "$r" ] && bash $H/s4.sh $l $r > $H/s4_$l.log 2>&1; echo "$(date +%T) s4 $l exit $?"
done
echo "$(date +%T) S3S4_DONE"
touch $H/S3S4_DONE
