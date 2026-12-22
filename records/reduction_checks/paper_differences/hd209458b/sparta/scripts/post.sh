#!/bin/bash
# SPARTA 5ab16f9 after calibration: positions, median image, optimal extraction (6 files at a time), gather; then
# Xue's stated fit on SPARTA's F444W bins (fit_sparta.py), 6 at a time.
set -uo pipefail
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hd209_errors
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
cd $H/work
FILES=$(ls cleaned_rateints_*.fits | sort)
[ "$(echo $FILES | wc -w)" = 10 ] || { echo "need 10 cleaned files"; exit 1; }
[ -s positions.txt ] || $PY $H/code/get_positions.py $FILES > $H/logs/positions.log 2>&1
echo "$(date +%T) positions done"
[ -f median_image.npy ] || $PY $H/code/get_med_image.py $FILES > $H/logs/medimage.log 2>&1
echo "$(date +%T) median image done"
n=0
for f in $FILES; do
  [ -f optx1d_$f ] && continue
  $PY $H/code/optimal_extract.py $f > $H/logs/opt_${f%.fits}.log 2>&1 &
  n=$((n+1)); [ $((n % 6)) = 0 ] && wait
done
wait
echo "$(date +%T) optimal extraction done"
[ -f data.pkl ] || $PY $H/code/gather_and_filter.py $(ls optx1d_cleaned_*.fits | sort) > $H/logs/gather.log 2>&1
echo "$(date +%T) gather done"
# Xue's SPARTA F444W bins wholly inside X_MIN..X_MAX (3.898-4.957 um): 3.92-4.92
n=0
for i in $(seq 0 24); do
  lo=$(python3 -c "print(round(3.92 + 0.04*$i, 2))"); hi=$(python3 -c "print(round(3.96 + 0.04*$i, 2))")
  $PY $H/scripts/fit_sparta.py $H/work/data.pkl $lo $hi xue_fit $H/logs/sparta_fits.jsonl > /dev/null 2>> $H/logs/fits.err &
  n=$((n+1)); [ $((n % 6)) = 0 ] && wait
done
wait
echo "$(date +%T) fits done"
touch $H/logs/post.finished
