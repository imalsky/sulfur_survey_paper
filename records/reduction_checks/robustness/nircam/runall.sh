#!/bin/bash
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/nircam
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
(for T in WASP-39b_F322W2 HD209458b_F322W2 HD189733b_F322W2 WASP-80b_F322W2 WASP-107b_F322W2 GJ3470b_F322W2; do taskset -c 36 $PY run_visit.py $T > run_$T.out 2>&1; done; taskset -c 36 $PY run_visit.py HD189733b_F322W2 r1fix > run_HD189733b_F322W2_r1fix.out 2>&1) &
(for T in HD209458b_F444W HD189733b_F444W WASP-80b_F444W WASP-107b_F444W GJ3470b_F444W; do taskset -c 37 $PY run_visit.py $T > run_$T.out 2>&1; done; taskset -c 37 $PY run_visit.py HD189733b_F444W r1fix > run_HD189733b_F444W_r1fix.out 2>&1) &
wait
touch alldone.marker
