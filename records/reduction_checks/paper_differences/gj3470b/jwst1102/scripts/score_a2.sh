#!/bin/bash
# Score A2: paired j1102 - c1093 and j1102_b - c1535_b, then Table 3 bars of j1102 and j1102_b (fit3.py).
E=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/gj3470b_e2e
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
cd $E/scripts
$PY cross_pair.py c1093 j1102 > $E/logs/cross_j1102_minus_c1093.log 2>&1
$PY cross_pair.py c1535_b j1102_b > $E/logs/cross_j1102b_minus_c1535b.log 2>&1
$PY fit3.py j1102 2 > $E/logs/fit3_j1102.log 2>&1
$PY fit3.py j1102_b 2 > $E/logs/fit3_j1102_b.log 2>&1
echo done > $E/logs/score_a2.done
