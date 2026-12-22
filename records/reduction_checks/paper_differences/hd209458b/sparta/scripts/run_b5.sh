#!/bin/bash
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hd209_errors
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
rm -f $H/logs/b5_scaled.jsonl
for b in "3.92 3.96" "4.48 4.52" "4.88 4.92"; do
  set -- $b
  $PY $H/scripts/fit_sparta_scaled.py $H/work/data.pkl $1 $2 scaled $H/logs/b5_scaled.jsonl 1.37 > /dev/null 2>> $H/logs/b5.err &
done
wait
touch $H/logs/b5.done
