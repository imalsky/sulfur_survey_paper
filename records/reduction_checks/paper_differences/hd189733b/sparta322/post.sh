#!/bin/bash
# SPARTA steps after remove_bkd, run copy code_post (rows cropped 18-48): positions and median image, optimal
# extraction (one process per file; the script treats files independently), gather_and_filter.
set -euo pipefail
R=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta_run
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
cd $R/work/p2
FILES=$(ls cleaned_rateints_*.fits | sort)
[ "$(echo $FILES | wc -w)" = 14 ] || { echo "need 14 cleaned files"; exit 1; }
if [ ! -f positions.txt ]; then
  $PY $R/code_post/get_positions_and_median_image.py $FILES > $R/logs/positions.log 2>&1
fi
echo "$(date +%T) positions done"
pids=()
for f in $FILES; do
  [ -f optx1d_$f ] && continue
  $PY $R/code_post/optimal_extract.py $f > $R/logs/opt_${f%.fits}.log 2>&1 &
  pids+=($!)
  while [ $(jobs -rp | wc -l) -ge 14 ]; do sleep 5; done
done
for p in "${pids[@]}"; do wait $p; done
echo "$(date +%T) optimal extraction done"
$PY $R/code_post/gather_and_filter.py $(ls optx1d_cleaned_*.fits | sort) > $R/logs/gather.log 2>&1
echo "$(date +%T) gather done"
touch $R/logs/post.finished
