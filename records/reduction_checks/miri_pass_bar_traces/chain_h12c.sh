#!/bin/bash
# When the second HAT-P-12b list ends, take the not-yet-claimed r1white channels from the end, 4 at a time.
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w80_miri
for i in $(seq 1 200); do [ -e $W/h12b.done ] && break; sleep 60; done
[ -e $W/h12b.done ] || exit 1
for ch in $(seq 24 -1 0); do echo "r1white $ch"; done > $W/jobs_h12c.txt
exec /usr/bin/taskset -c 38-43 /bin/bash $W/run_jobs_h12_claim.sh $W/jobs_h12c.txt 4 $W/h12c.done
