#!/bin/bash
# HD 209458b F444W: group-level background Stages 1-2, all 10 segments on home, then the Stage 3 rungs and Stage 4.
set -euo pipefail
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/stage_reruns/hd209
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
cd $H
source /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/stage_reruns/env.sh
echo "$(date +%T) start glbs"
$PY s12_seg.py glbs 1 9 $H/cal_glbs 001 002 003 004 005 006 007 008 009 010
echo "$(date +%T) S12_DONE"; touch $H/S12_DONE
bash $H/run_s3.sh
