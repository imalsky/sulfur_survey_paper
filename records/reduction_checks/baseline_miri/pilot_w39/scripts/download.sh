#!/bin/bash
# Download the uncal files of program 2783 obs 1, retrying up to 4 times; writes logs/download.done on success.
D=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/pilots/miri
SCRIPTS=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/pilot_w39/scripts
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
for i in 1 2 3 4; do
  taskset -c 28-34 $PY -E -s $SCRIPTS/query_mast_miri.py 2783 1 $D/uncal download && { touch $D/logs/download.done; exit 0; }
  echo "attempt $i failed"; sleep 30
done
touch $D/logs/download.failed
