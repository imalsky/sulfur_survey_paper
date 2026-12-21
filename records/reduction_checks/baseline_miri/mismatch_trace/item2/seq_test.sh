#!/bin/bash
# fit ours_ramp (and record) with different chunk layouts of the 28 channels: Eureka! may start a channel from the previous channel's solution
source /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item2/env.sh
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item2
for N in 28 4 2; do
  D=seq_n$N; mkdir -p $D
  taskset -c 45 $PY run_fit2.py $D lsq --setups=ours_ramp,record > $D/white.log 2>&1
  for ((K=0;K<N;K++)); do taskset -c 45 $PY run_fit2.py $D lsq $K $N --setups=ours_ramp,record > $D/ch_$K.log 2>&1; done
  echo done $N >> seq_done.txt
done
