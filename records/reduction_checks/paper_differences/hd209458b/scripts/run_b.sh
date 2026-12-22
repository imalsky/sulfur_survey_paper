#!/bin/bash
# Item 2 (b): baseline variants of Xue's stated fit on the all-Xue-settings light curves (free Kipping LD, Xue orbit
# and trim): quadratic and cubic baselines, and linear times a free exponential ramp. Two streams (args: stream id).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
I=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item2
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
XUE=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/stage_reruns/hd209/s4/glbs_xue/S4_2026-12-21_hd209458b_f444w_nrcalong_run1/ap8_bg13/S4_hd209458b_f444w_nrcalong_ap8_bg13_LCData.h5
if [ "$1" = 1 ]; then
  for ch in $(seq 0 24); do $PY $I/scripts/fit_recipe.py xue_free_ramp $XUE $ch free 1 1 $I/logs/b_fits.jsonl > /dev/null; done
else
  for ch in $(seq 0 24); do $PY $I/scripts/fit_recipe.py xue_free_poly2 $XUE $ch free 2 0 $I/logs/b_fits2.jsonl > /dev/null; done
  for ch in 0 6 12 18 24; do $PY $I/scripts/fit_recipe.py xue_free_poly3 $XUE $ch free 3 0 $I/logs/b_fits2.jsonl > /dev/null; done
fi
touch $I/logs/B$1_DONE
