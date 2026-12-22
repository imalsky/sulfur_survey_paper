#!/bin/bash
# SPARTA (commit 5254ab5, F444W run copy) on HD 189733b F444W (1633/5), one lane.
# usage: lane.sh PASS LANE SEG [SEG ...]
#   PASS 1: calibrate.py, keep RESIDUALS1, delete the rateints.
#   PASS 2: calibrate.py --median-residuals; on the same rateints remove_bkd.py (cropped output) and oursbkd444.py
#           (SPARTA calibration + our background, the calibration/background split); delete the rateints; delete
#           the uncal segment once both outputs exist.
set -euo pipefail
PASS=$1; LANE=$2; shift 2
S=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta444
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
RAW=$S/uncal
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 MPLBACKEND=Agg
for SEG in "$@"; do
  U=$RAW/jw01633005001_04103_00001-seg${SEG}_nrcalong_uncal.fits
  RI=rateints_jw01633005001_04103_00001-seg${SEG}_nrcalong.fits
  if [ "$PASS" = 1 ]; then
    cd $S/work/p1
    [ -f res1_$RI ] && continue
    $PY $S/code_cal/calibrate.py $U
    $PY $S/keep_res1.py $RI
    rm -f $RI
  else
    cd $S/work/p2
    if [ ! -f cleaned_$RI ] || [ ! -f $S/work/oursbkd/${RI%.fits}.npz ]; then
      $PY $S/code_cal/calibrate.py --median-residuals $S/work/p1/median_residuals.npy $U
      [ -f $S/work/oursbkd/${RI%.fits}.npz ] || $PY $S/oursbkd444.py seg $S/work/p2/$RI
      [ -f cleaned_$RI ] || $PY $S/code_cal/remove_bkd.py $RI
      rm -f $RI
    fi
    [ -f cleaned_$RI ] && [ -f $S/work/oursbkd/${RI%.fits}.npz ] && rm -f $U
  fi
  echo "$(date +%T) pass $PASS seg $SEG done"
done
touch $S/logs/lane_p${PASS}_${LANE}.finished
