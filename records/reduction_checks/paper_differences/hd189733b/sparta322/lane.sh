#!/bin/bash
# SPARTA (commit 5254ab5, run copy) on HD 189733b F322W2, one lane.
# usage: lane.sh PASS LANE SEG [SEG ...]   PASS 1: calibrate, keep RESIDUALS1, delete rateints.
#                                          PASS 2: calibrate --median-residuals, remove_bkd (slim), delete rateints.
set -euo pipefail
PASS=$1; LANE=$2; shift 2
R=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta_run
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
RAW=/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD189733b_F322W2/uncal
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 MPLBACKEND=Agg
for SEG in "$@"; do
  U=$RAW/jw01633004001_04103_00001-seg${SEG}_nrcalong_uncal.fits
  RI=rateints_jw01633004001_04103_00001-seg${SEG}_nrcalong.fits
  if [ "$PASS" = 1 ]; then
    cd $R/work/p1
    [ -f res1_$RI ] && continue
    $PY $R/code_cal/calibrate.py $U
    $PY $R/keep_res1.py $RI
    rm -f $RI
  else
    cd $R/work/p2
    [ -f cleaned_$RI ] && continue
    $PY $R/code_cal/calibrate.py --median-residuals $R/work/p1/median_residuals.npy $U
    $PY $R/code_cal/remove_bkd.py $RI
    rm -f $RI
  fi
  echo "$(date +%T) pass $PASS seg $SEG done"
done
touch $R/logs/lane_p${PASS}_${LANE}.finished
