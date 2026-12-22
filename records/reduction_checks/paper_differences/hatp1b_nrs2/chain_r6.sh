#!/bin/bash
# usage: chain_r6.sh WAIT_UNIT then the arguments of run_r6.sh (waits, in bounded polls, for WAIT_UNIT to end)
W=$1; shift
for i in $(seq 1 720); do systemctl --user is-active --quiet $W || break; sleep 60; done
exec /bin/bash /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/run_r6.sh "$@"
