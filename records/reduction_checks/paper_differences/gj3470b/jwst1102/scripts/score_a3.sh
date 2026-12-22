#!/bin/bash
# Score A3: paired F444W j1102_444 - item3 f444w (cross444.py), then Table 4 bars of j1102_444 (fit444.py).
E=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/gj3470b_e2e
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
cd $E/scripts
$PY cross444.py > $E/logs/cross444.out 2>&1
$PY fit444.py 8 > $E/logs/fit444.out 2>&1
echo done > $E/logs/score_a3.done
