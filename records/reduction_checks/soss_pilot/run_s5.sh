#!/bin/bash
# usage: run_s5.sh VISIT GRID NSTEPS NBURN [VARIANT] [ORDERS]   Channel fits per order, each under 100 minutes.
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/soss_pilot
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
for o in ${6:-1 2}; do
    timeout 100m "$PY" -E -s $P/pilot.py $1 s5 $2 $o $3 $4 $5 || { echo "S5 $2 order $o FAILED"; exit 1; }
done
