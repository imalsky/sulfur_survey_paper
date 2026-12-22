#!/bin/bash
# More ramp channels (linear x free exponential ramp, free LD) once the (a) unit has finished.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
I=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item2
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
XUE=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/stage_reruns/hd209/s4/glbs_xue/S4_2026-12-21_hd209458b_f444w_nrcalong_run1/ap8_bg13/S4_hd209458b_f444w_nrcalong_ap8_bg13_LCData.h5
for i in $(seq 1 120); do [ -f $I/logs/A_DONE ] && break; sleep 60; done
for ch in 3 9 15 21; do $PY $I/scripts/fit_recipe.py xue_free_ramp $XUE $ch free 1 1 $I/logs/b_fits3.jsonl > /dev/null; done
touch $I/logs/B3_DONE
