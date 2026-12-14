#!/bin/bash
# Random prior draws (T-P and lnKzz) per planet, one core each, no new solve after the deadline.
cd /home/imalsky/VULCAN_Project/vulcan-retrieval || exit 1
unset PYTHONSAFEPATH VULCAN3_SOLVER VULCAN3_CHEM_RHS XLA_FLAGS
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
PY=/home/imalsky/VULCAN_Project/.venv/bin/python
S=scratch/co_bound
DL=1796947154
run() { taskset -c $1 $PY $S/co_bound.py runs/survey/$2_all.yaml $S/res/$2_rand$3.json --random-seed $3 --deadline $DL > $S/logs/$2_rand$3.log 2>&1 & }
run 21 wasp107b 101
run 22 wasp39b 102
run 23 toi1130b 103
while [ ! -f $S/logs/DONE ]; do sleep 10; done
c=8
for spec in wasp107b:111 wasp39b:112 toi1130b:113 hd209458b:114 wasp17b:115 tres4b:116 wasp107b:121 wasp39b:122 toi1130b:123 hd209458b:124 wasp17b:125 tres4b:126 wasp39b:132; do
  run $c ${spec%%:*} ${spec##*:}
  c=$((c+1))
done
wait
echo done > $S/logs/DONE2
