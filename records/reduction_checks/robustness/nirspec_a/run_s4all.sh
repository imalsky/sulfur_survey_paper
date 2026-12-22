#!/bin/bash
. /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/nirspec_a/env.sh
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/nirspec_a
for pd in WASP-39b:nrs1 WASP-39b:nrs2 HAT-P-26b:nrs1 HAT-P-26b:nrs2 WASP-96b:nrs1 WASP-96b:nrs2 TOI-1130b:nrs1 TOI-1130b:nrs2 HAT-P-12b:nrs1 WASP-166b:nrs1; do
  p=${pd%%:*}; d=${pd##*:}
  for v in ref sig3 sig4 sig7 noclip box20 unbin std oldS3; do
    taskset -c 13 $PY s4rerun.py $p $d $v >> s4all.log 2>&1 || echo "FAILED $p $d $v" >> s4all.log
  done
done
echo ALLDONE >> s4all.log
