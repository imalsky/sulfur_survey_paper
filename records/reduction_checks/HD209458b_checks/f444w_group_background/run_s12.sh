#!/bin/bash
# HD 209458b F444W Stages 1-2: reproduction segment (production settings) then group-level background, all segments.
set -euo pipefail
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/stage_reruns/hd209
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
N=9
cd $H
source /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/stage_reruns/env.sh
echo "$(date +%T) start"
$PY s12_seg.py nog 0 $N $H/cal_nog 001
$PY s3_run.py repro_nog $H/cal_nog $N
$PY compare_std.py $(ls $H/s3/repro_nog/Stage3/S3_*/ap5_bg15/*SpecData.h5)
rm -rf $H/cal_nog $H/s3/repro_nog/cal
touch $H/REPRO_DONE
$PY s12_seg.py glbs 1 $N /scratch/imalsky/stage_reruns/cal_glbs 001 002
$PY s12_seg.py glbs 1 $N $H/cal_glbs 003 004 005 006 007 008 009 010
for f in /scratch/imalsky/stage_reruns/cal_glbs/*calints.fits; do ln -sf $f $H/cal_glbs/; done
echo "$(date +%T) S12_DONE"
touch $H/S12_DONE
