#!/bin/bash
# Review point E: Xue's stated Eureka! fit with dynamic nested sampling, on the all-Xue-settings light curves with
# the 9-sigma Stage 4 clip (s4/xue_sig9), LD free; NPAR channels at once. The 1.6x photon-noise exclusion is
# applied when summarising (summarize_e.py).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
I=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item2
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
LC=$I/s4/xue_sig9/S4_2026-12-21_hd209458b_f444w_nrcalong_run1/ap8_bg13/S4_hd209458b_f444w_nrcalong_ap8_bg13_LCData.h5
NPAR=${NPAR:-12}
for ch in $(seq 0 24); do
  $PY $I/scripts/fit_recipe_dyn.py xue_sig9_dyn $LC $ch free 1 0 $I/logs/e_fits.jsonl > /dev/null &
  while [ $(jobs -rp | wc -l) -ge $NPAR ]; do sleep 5; done
done
wait
touch $I/logs/E_DONE
