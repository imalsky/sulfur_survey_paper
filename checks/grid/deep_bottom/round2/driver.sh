#!/bin/bash
# Twenty lanes on CPUs 20-39, one single-threaded process per column, pulling jobs.txt lines in order.
cd /home/imalsky/VULCAN_Project/vulcan-retrieval || exit 1
unset PYTHONSAFEPATH VULCAN3_SOLVER VULCAN3_CHEM_RHS XLA_FLAGS
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
PY=/home/imalsky/VULCAN_Project/.venv/bin/python
S=scratch/deep_bottom/round2
for r in VULCAN-JAX vulcan-forward vulcan-retrieval; do
  echo "$r $(git -C /home/imalsky/VULCAN_Project/$r rev-parse HEAD) diff $(git -C /home/imalsky/VULCAN_Project/$r diff | sha1sum | cut -c1-12)" >> $S/logs/code_start.txt
done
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
    taskset -c "$core" $PY $S/run_case2.py "$1" "$2" --cases "$3" >> "$S/logs/$1_$2_$3.log" 2>&1
    echo "$(date +%T) core $core job $k exit $?" >> $S/logs/driver.log
  done
}
for c in $(seq 20 39); do lane "$c" & done
wait
for r in VULCAN-JAX vulcan-forward vulcan-retrieval; do
  echo "$r $(git -C /home/imalsky/VULCAN_Project/$r rev-parse HEAD) diff $(git -C /home/imalsky/VULCAN_Project/$r diff | sha1sum | cut -c1-12)" >> $S/logs/code_end.txt
done
echo done > $S/logs/DONE
