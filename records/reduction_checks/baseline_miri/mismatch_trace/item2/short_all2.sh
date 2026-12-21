#!/bin/bash
source /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item2/env.sh
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item2
for K in 8 7 6 5 4 2 1 0 19 18 17 16 14 13; do
  [ -d run_short/record/short_chunk$(printf %02d $K) ] && continue
  taskset -c 45 $PY run_fit2.py run_short short $K 28 --setups=record > run_short/ch2_$K.log 2>&1
  echo $K >> short_done2.txt
done
