#!/bin/bash
O=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
for F in F444W F322W2; do
  taskset -c 40-41 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $O/fitopt.py $F 1000 2 > $O/logs/fitopt_${F}_v2.log 2>&1
done
touch $O/fitboth.finished
