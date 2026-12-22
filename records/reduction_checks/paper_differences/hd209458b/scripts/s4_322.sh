#!/bin/bash
# Stage 4 (pub grid) of one Stage 3 run with the frozen driver; output moved to hd209/s4/LABEL.
# usage: s4.sh LABEL S3RUNDIR
set -euo pipefail
LABEL=$1; RUN=$2
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item2
F=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item2/frozen
TOP=$F/data/inhouse_reductions/HD209458b_F322W2
mkdir -p $TOP/nrcalong/Stage3 $H/s4_322
rm -f $TOP/nrcalong/Stage3/S3_*
ln -s "$RUN" $TOP/nrcalong/Stage3/S3_$LABEL
touch -h $TOP/nrcalong/Stage3/S3_$LABEL
rm -rf $TOP/nrcalong/Stage4_pub
cd $F/code/reduction_pipeline
/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s reduce.py HD209458b_F322W2 nrcalong s4 pub
rm -rf $H/s4_322/$LABEL
mv $TOP/nrcalong/Stage4_pub $H/s4_322/$LABEL
find $H/s4_322/$LABEL -name '*LCData.h5'
