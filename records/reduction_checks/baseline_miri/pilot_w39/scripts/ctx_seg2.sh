#!/bin/bash
# Stage 1-2 of segment 2 under the record's CRDS context jwst_1045 (its reference files, jwst 2.0.1 code).
# usage: ctx_seg2.sh
M=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/pilots/miri
SCRIPTS=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/pilot_w39/scripts
CRDS_CONTEXT=jwst_1045.pmap bash $SCRIPTS/pool.sh $M/jobs/ctx_seg2.txt 28
