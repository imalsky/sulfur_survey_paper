#!/bin/bash
# Quadratic u1 u2 free directly (uniform [0,1] each), Xue recipe otherwise, after the ramp stream on this core ends.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
I=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item2
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
XUE=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/stage_reruns/hd209/s4/glbs_xue/S4_2026-12-21_hd209458b_f444w_nrcalong_run1/ap8_bg13/S4_hd209458b_f444w_nrcalong_ap8_bg13_LCData.h5
for i in $(seq 1 240); do [ -f $I/logs/B1_DONE ] && break; sleep 60; done
for ch in 0 6 12 18 24; do $PY $I/scripts/fit_recipe2.py xue_u01 $XUE $ch u01 1 0 $I/logs/b_fits4.jsonl > /dev/null; done
touch $I/logs/B4_DONE
