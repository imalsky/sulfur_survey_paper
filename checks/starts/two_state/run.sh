#!/bin/bash
# Eight continuations, one core each, then a done marker.
. /home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/ml_start/env.sh
D=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/two_state
mkdir -p "$D/out" "$D/logs"
core=8
for d in 37 45 46 29; do
  for a in cold near; do
    taskset -c $core $PY -u "$D/cont.py" $a $d > "$D/logs/${a}_${d}.log" 2>&1 &
    core=$((core + 1))
  done
done
wait
touch "$D/out/done"
