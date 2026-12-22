#!/bin/bash
# Item 2 (a): Xue's stated Eureka! fit (Kipping q1 q2 free, c0 + c1 t, trim 990, Xue a/R* and i) on all 25 pub-grid
# channels of production and of the all-Xue-settings Stage 4 light curves, then fixed-LD on the latter.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
I=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item2
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
R=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/stage_reruns/hd209/s4
PROD=$R/prod/S4_2026-12-21_hd209458b_f444w_nrcalong_run1/ap5_bg15/S4_hd209458b_f444w_nrcalong_ap5_bg15_LCData.h5
XUE=$R/glbs_xue/S4_2026-12-21_hd209458b_f444w_nrcalong_run1/ap8_bg13/S4_hd209458b_f444w_nrcalong_ap8_bg13_LCData.h5
for ch in $(seq 0 24); do
  $PY $I/scripts/fit_recipe.py xue_free $XUE $ch free 1 0 $I/logs/a_fits.jsonl > /dev/null
  $PY $I/scripts/fit_recipe.py prod_free $PROD $ch free 1 0 $I/logs/a_fits.jsonl > /dev/null
done
touch $I/logs/A_FREE_DONE
for ch in $(seq 0 24); do
  $PY $I/scripts/fit_recipe.py xue_fixed $XUE $ch fixed 1 0 $I/logs/a_fits.jsonl > /dev/null
  $PY $I/scripts/fit_recipe.py prod_fixed $PROD $ch fixed 1 0 $I/logs/a_fits.jsonl > /dev/null
done
touch $I/logs/A_DONE
