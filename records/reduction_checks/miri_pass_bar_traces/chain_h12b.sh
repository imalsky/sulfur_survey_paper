#!/bin/bash
# Start the second HAT-P-12b job list on 38-43 once the WASP-80b batch 3 has ended (bounded wait).
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w80_miri
for i in $(seq 1 200); do [ -e $W/b3.done ] && break; sleep 60; done
[ -e $W/b3.done ] || exit 1
exec /usr/bin/taskset -c 38-43 /bin/bash $W/run_jobs_h12.sh $W/jobs_h12b.txt 4 $W/h12b.done
