#!/bin/bash
# Eight lanes on CPUs 20-27 for the extra 1000-bar columns, one single-threaded process per column, pulling jobs.txt lines in order.
cd /home/imalsky/VULCAN_Project/vulcan-retrieval || exit 1
unset PYTHONSAFEPATH VULCAN3_SOLVER VULCAN3_CHEM_RHS XLA_FLAGS
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
PY=/home/imalsky/VULCAN_Project/.venv/bin/python
S=scratch/deep_bottom/round2
for r in VULCAN-JAX vulcan-forward vulcan-retrieval; do
  echo "$r $(git -C /home/imalsky/VULCAN_Project/$r rev-parse HEAD) diff $(git -C /home/imalsky/VULCAN_Project/$r diff | sha1sum | cut -c1-12)" >> $S/logs/code_start_b.txt
done
echo 0 > $S/logs/next_b
lane() {
  local core=$1
  while true; do
    local k
    k=$(flock $S/logs/next_b.lock bash -c "k=\$(cat $S/logs/next_b); echo \$((k+1)) > $S/logs/next_b; echo \$k")
    local line
    line=$(sed -n "$((k+1))p" $S/jobs_b.txt)
    [ -z "$line" ] && break
    set -- $line
    echo "$(date +%T) core $core job $k: $line" >> $S/logs/driver_b.log
    taskset -c "$core" $PY $S/run_extra1000.py "$1" "$2" --cases "$3" >> "$S/logs/$1_$2_$3.log" 2>&1
    echo "$(date +%T) core $core job $k exit $?" >> $S/logs/driver_b.log
  done
}
for c in $(seq 20 27); do lane "$c" & done
wait
for r in VULCAN-JAX vulcan-forward vulcan-retrieval; do
  echo "$r $(git -C /home/imalsky/VULCAN_Project/$r rev-parse HEAD) diff $(git -C /home/imalsky/VULCAN_Project/$r diff | sha1sum | cut -c1-12)" >> $S/logs/code_end_b.txt
done
echo done > $S/logs/DONE_b
