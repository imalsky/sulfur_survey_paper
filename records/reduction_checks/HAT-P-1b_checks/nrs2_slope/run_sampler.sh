#!/bin/bash
# Runs the s3_sampler.py arms in sequence on CPUs 70-74,76-78; writes logs/sampler_done when finished.
set -u
D=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
rm -f $D/logs/sampler_done $D/logs/s3_sampler.log
for a in fixed_mps2 u01 n005 n010 n020; do
  timeout 1800 taskset -c 70-74,76-78 env OMP_NUM_THREADS=1 $PY $D/s3_sampler.py $a 8 || echo "arm $a failed: $?"
done
for a in u01 n010 fixed_mps2; do
  timeout 1800 taskset -c 70-74,76-78 env OMP_NUM_THREADS=1 $PY $D/s3_sampler.py $a 8 inject || echo "inject $a failed: $?"
done
date > $D/logs/sampler_done
