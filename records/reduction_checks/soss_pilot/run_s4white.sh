#!/bin/bash
# usage: run_s4white.sh VISIT GRID...   Stage 4 for every grid and order, then the two white-light fits at once.
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/soss_pilot
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
v=$1; shift
for g in "$@"; do for o in 1 2; do
    timeout 100m "$PY" -E -s $P/pilot.py $v s4 $g $o || { echo "S4 $g $o FAILED"; exit 1; }
done; done
echo "DISK after stage 4: $(du -sm /scratch/imalsky/soss_pilot | cut -f1) MB"
timeout 100m "$PY" -E -s $P/pilot.py $v white 1 > $P/logs/${v}_white1.out 2>&1 &
p1=$!
timeout 100m "$PY" -E -s $P/pilot.py $v white 2 > $P/logs/${v}_white2.out 2>&1 &
p2=$!
wait $p1; r1=$?; wait $p2; r2=$?
tail -1 $P/logs/${v}_white1.out; tail -1 $P/logs/${v}_white2.out
[ $r1 -eq 0 ] && [ $r2 -eq 0 ] || { echo "WHITE FAILED $r1 $r2"; exit 1; }
