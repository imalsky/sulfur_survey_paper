#!/bin/bash
# Run Stages 3 and 4 of each named Stage 3 arm in turn on CPUS: s3arms.sh CPUS ARM [ARM ...]
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/pilots/nircam
SCRIPTS=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_nircam/pilot_f322w2/scripts
CPUS=$1; shift
for A in "$@"; do /bin/bash "$SCRIPTS/stage.sh" "$CPUS" "$A" 3 4; done
date -Is > "$P/runs/.s3arms_done_$1"
