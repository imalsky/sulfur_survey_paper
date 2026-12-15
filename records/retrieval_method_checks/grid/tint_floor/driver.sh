#!/bin/bash
# Four single-thread lanes, one per planet and bottom, on CPUs 24-27. Run from the vulcan-retrieval root.
set -u
cd /home/imalsky/VULCAN_Project/vulcan-retrieval || exit 1
unset PYTHONSAFEPATH VULCAN3_SOLVER VULCAN3_CHEM_RHS XLA_FLAGS
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1
PY=/home/imalsky/VULCAN_Project/.venv/bin/python
T=scratch/tint_floor
COLD="100:0.0 100:6.91 150:0.0 150:6.91 200:0.0 200:6.91 300:0.0 300:6.91"
# the WASP-39b posterior's median column (Tirr, kappa, gamma), at two interior temperatures
HOT="100:0.0:-0.38:-2.16:1007 200:0.0:-0.38:-2.16:1007 100:6.91:-0.38:-2.16:1007"
cpu=24
for job in "w39b 100" "w39b 1000" "hatp12b 100" "hatp12b 1000"; do
    set -- $job
    cases="$COLD"; [ "$1" = w39b ] && cases="$COLD $HOT"
    taskset -c $cpu "$PY" $T/run_case.py "$1" "$2" --cases $cases > $T/logs/$1_$2.log 2>&1 &
    cpu=$((cpu + 1))
done
wait
date '+%F %T' > $T/ALL_DONE
