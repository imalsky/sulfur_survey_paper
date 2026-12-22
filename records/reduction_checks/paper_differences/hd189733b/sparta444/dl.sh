#!/bin/bash
S=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta444
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
Q=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item2/frozen/code/reduction_pipeline/query_mast.py
for try in 1 2 3 4; do
  $PY $Q 1633 5 $S/uncal download nrcalong && { touch $S/logs/dl.finished; exit 0; }
  echo "$(date +%T) download try $try failed"; sleep 30
done
touch $S/logs/dl.failed
