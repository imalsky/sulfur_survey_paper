#!/bin/bash
# SPARTA commit 5ab16f9 (run copy in ../code) on HD 209458b F444W (1274/3): per segment calibrate.py then
# remove_bkd.py; the rateints is deleted once the cleaned file exists. The uncal files are production's and are only read.
# usage: lane.sh SEG [SEG ...]
set -euo pipefail
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hd209_errors
RAW=/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD209458b_F444W/uncal
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 MPLBACKEND=Agg PYTHONPATH=$H/code
cd $H/work
for SEG in "$@"; do
  RI=rateints_jw01274003001_04103_00001-seg${SEG}_nrcalong.fits
  [ -f cleaned_$RI ] && continue
  free=$(quota -w | awk 'END{print int(($3-$2)/1048576)}')
  [ "$free" -ge 25 ] || { echo "home free $free GB < 25: stop"; exit 1; }
  [ -f $RI ] || $PY $H/code/calibrate.py $RAW/jw01274003001_04103_00001-seg${SEG}_nrcalong_uncal.fits > $H/logs/cal_$SEG.log 2>&1
  $PY $H/code/remove_bkd.py $RI > $H/logs/bkd_$SEG.log 2>&1
  [ -f cleaned_$RI ] && rm -f $RI
  echo "$(date +%T) seg $SEG done"
done
touch $H/logs/lane_$(echo "$@" | tr ' ' '_').finished
