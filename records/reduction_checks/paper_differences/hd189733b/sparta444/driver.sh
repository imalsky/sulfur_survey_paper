#!/bin/bash
# SPARTA end to end on HD 189733b F444W (1633/5), then the calibration/background/extraction arms.
set -euo pipefail
S=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta444
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
L=$S/lane.sh
LANES=("001 005 009" "002 006 010" "003 007 011" "004 008")
echo "$(date +%T) start"
for P in 1 2; do
  if [ "$P" = 2 ] && [ ! -f $S/work/p1/median_residuals.npy ]; then
    (cd $S/work/p1 && $PY $S/code_cal/get_med_residuals.py $(ls res1_rateints_*.fits | sort) > $S/logs/medres.log 2>&1)
    echo "$(date +%T) median residuals done"
  fi
  pids=()
  for i in "${!LANES[@]}"; do
    bash $L $P $i ${LANES[$i]} > $S/logs/p${P}_lane$i.log 2>&1 &
    pids+=($!)
  done
  for p in "${pids[@]}"; do wait $p; done
  for i in "${!LANES[@]}"; do [ -f $S/logs/lane_p${P}_$i.finished ] || { echo "pass $P lane $i failed"; exit 1; }; done
  echo "$(date +%T) pass $P done"
done
# post: positions and median image, optimal extraction (one process per file), gather_and_filter
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
cd $S/work/p2
FILES=$(ls cleaned_rateints_*.fits | sort)
[ "$(echo $FILES | wc -w)" = 11 ] || { echo "need 11 cleaned files"; exit 1; }
[ -f positions.txt ] || $PY $S/code_post/get_positions_and_median_image.py $FILES > $S/logs/positions.log 2>&1
echo "$(date +%T) positions done"
pids=()
for f in $FILES; do
  [ -f optx1d_$f ] && continue
  $PY $S/code_post/optimal_extract.py $f > $S/logs/opt_${f%.fits}.log 2>&1 &
  pids+=($!)
done
for p in "${pids[@]}"; do wait $p; done
echo "$(date +%T) optimal extraction done"
$PY $S/code_post/gather_and_filter.py $(ls optx1d_cleaned_*.fits | sort) > $S/logs/gather.log 2>&1
echo "$(date +%T) gather done"
$PY $S/oursbkd444.py pkl > $S/logs/oursbkd_pkl.log 2>&1
$PY $S/arms444.py 6 > $S/logs/arms.log 2>&1
echo "$(date +%T) arms done"
touch $S/logs/driver.finished
