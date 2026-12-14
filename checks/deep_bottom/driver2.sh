#!/bin/bash
# The second round: four lanes on CPUs 20-23, each starting when the first round has freed its core.
cd /home/imalsky/VULCAN_Project/vulcan-retrieval || exit 1
unset PYTHONSAFEPATH VULCAN3_SOLVER VULCAN3_CHEM_RHS XLA_FLAGS
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
PY=/home/imalsky/VULCAN_Project/.venv/bin/python
S=scratch/deep_bottom
echo 0 > $S/logs/next2
lane() {
  local core=$1
  # start once run_case.py has its --cases option and this core's first-round lane has no job left
  until [ -e $S/logs/v2_ready ] && grep -q "job 11:" $S/logs/driver.log \
        && grep "core $core job" $S/logs/driver.log | tail -1 | grep -q exit; do sleep 10; done
  while true; do
    local k
    k=$(flock $S/logs/next2.lock bash -c "k=\$(cat $S/logs/next2); echo \$((k+1)) > $S/logs/next2; echo \$k")
    local line
    line=$(sed -n "$((k+1))p" $S/jobs2.txt)
    [ -z "$line" ] && break
    set -- $line
    echo "$(date +%T) core $core job $k: $line" >> $S/logs/driver2.log
    taskset -c $core $PY $S/run_case.py $1 $2 --cases $3 $4 >> $S/logs/$1_$2.log 2>&1
    echo "$(date +%T) core $core job $k exit $?" >> $S/logs/driver2.log
  done
}
for c in 20 21 22 23; do lane $c & done
wait
echo done > $S/logs/DONE2
