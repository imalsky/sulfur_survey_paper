#!/bin/bash
# Download the WASP-39b F322W2 uncal files (program 1366 obs 2, nrcalong) with up to 4 tries.
# Writes uncal/.downloaded on success, uncal/.download_failed otherwise.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/pilots/nircam
SCRIPTS=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_nircam/pilot_f322w2/scripts
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
rm -f "$P/uncal/.downloaded" "$P/uncal/.download_failed"
for try in 1 2 3 4; do
  echo "try $try $(date -Is)"
  if taskset -c 20-21 "$PY" -E -s "$SCRIPTS/query_mast_nircam.py" 1366 2 "$P/uncal" download nrcalong; then
    date -Is > "$P/uncal/.downloaded"
    exit 0
  fi
  sleep 30
done
date -Is > "$P/uncal/.download_failed"
exit 1
