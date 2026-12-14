#!/bin/bash
# Random prior draws on the cores the first job has freed, one core each, no new solve after the deadline.
cd /home/imalsky/VULCAN_Project/vulcan-retrieval || exit 1
unset PYTHONSAFEPATH VULCAN3_SOLVER VULCAN3_CHEM_RHS XLA_FLAGS
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
PY=/home/imalsky/VULCAN_Project/.venv/bin/python
S=scratch/co_bound
DL=1796947440
run() { taskset -c $1 $PY $S/co_bound.py runs/survey/$2_all.yaml $S/res/$2_rand$3.json --random-seed $3 --deadline $DL > $S/logs/$2_rand$3.log 2>&1 & }
run 9 wasp107b 201
run 11 wasp39b 202
run 12 toi1130b 203
run 13 hd209458b 204
run 15 wasp17b 205
run 17 tres4b 206
run 18 wasp107b 211
run 19 wasp39b 212
run 20 toi1130b 213
run 21 hd209458b 214
run 22 wasp17b 215
run 23 tres4b 216
wait
echo done > $S/logs/DONE3
