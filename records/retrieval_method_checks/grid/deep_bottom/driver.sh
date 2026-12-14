#!/bin/bash
# Four lanes on CPUs 20-23, one single-threaded process each, pulling jobs.txt lines in order.
cd /home/imalsky/VULCAN_Project/vulcan-retrieval || exit 1
unset PYTHONSAFEPATH VULCAN3_SOLVER VULCAN3_CHEM_RHS XLA_FLAGS
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
PY=/home/imalsky/VULCAN_Project/.venv/bin/python
S=scratch/deep_bottom
echo 0 > $S/logs/next
lane() {
  local core=$1
  while true; do
    local k
    k=$(flock $S/logs/next.lock bash -c "k=\$(cat $S/logs/next); echo \$((k+1)) > $S/logs/next; echo \$k")
    local line
    line=$(sed -n "$((k+1))p" $S/jobs.txt)
    [ -z "$line" ] && break
    set -- $line
    echo "$(date +%T) core $core job $k: $line" >> $S/logs/driver.log
    taskset -c $core $PY $S/run_case.py $1 $2 --only $3 $4 >> $S/logs/$1_$2.log 2>&1
    echo "$(date +%T) core $core job $k exit $?" >> $S/logs/driver.log
  done
}
for c in 20 21 22 23; do lane $c & done
wait
echo done > $S/logs/DONE
