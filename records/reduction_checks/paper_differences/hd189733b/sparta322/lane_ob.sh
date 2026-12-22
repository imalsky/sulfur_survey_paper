#!/bin/bash
# SPARTA calibrate.py pass 2 (median residuals of pass 1), then OUR background and the hw9 box (sparta_oursbkd.py)
# in place of remove_bkd.py; the rateints are deleted after each segment.
# usage: lane_ob.sh LANE SEG [SEG ...]
set -euo pipefail
LANE=$1; shift
R=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta_run
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
RAW=/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD189733b_F322W2/uncal
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 MPLBACKEND=Agg
mkdir -p $R/work/p2ob
cd $R/work/p2ob
for SEG in "$@"; do
  U=$RAW/jw01633004001_04103_00001-seg${SEG}_nrcalong_uncal.fits
  RI=rateints_jw01633004001_04103_00001-seg${SEG}_nrcalong.fits
  [ -f $R/work/oursbkd/${RI%.fits}.npz ] && continue
  $PY $R/code_cal/calibrate.py --median-residuals $R/work/p1/median_residuals.npy $U
  $PY /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta_oursbkd.py seg $R/work/p2ob/$RI
  rm -f $RI
  echo "$(date +%T) seg $SEG done"
done
touch $R/logs/lane_ob_${LANE}.finished
