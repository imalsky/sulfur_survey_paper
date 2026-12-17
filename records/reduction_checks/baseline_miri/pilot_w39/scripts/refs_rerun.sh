#!/bin/bash
# Stage 1-2 of the g08 and refs1045 variants, then Stages 3-5 of the main plan (fits at lsq_tol 1e-8) and of
# plan_refs (null fits, the two variants, the record's light curves refitted). Writes logs/refs_rerun.DONE.
# usage: refs_rerun.sh
M=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/pilots/miri
SCRIPTS=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/pilot_w39/scripts
bash $SCRIPTS/pool.sh $M/jobs/s12_refs.txt
bash $SCRIPTS/downstream.sh $M/jobs/plan_main.txt
bash $SCRIPTS/downstream.sh $M/jobs/plan_refs.txt
date '+%F %T' > $M/logs/refs_rerun.DONE
