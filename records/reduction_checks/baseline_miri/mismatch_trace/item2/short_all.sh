#!/bin/bash
source /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item2/env.sh
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item2
# red channels first, then controls, then the rest
for K in 26 25 24 23 22 21 20 15 9 3 10 11 12 13 14 16 17 18 19 0 1 2 4 5 6 7 8; do
  taskset -c 44 $PY run_fit2.py run_short short $K 28 --setups=record > run_short/ch_$K.log 2>&1
  echo $K >> short_done.txt
done
