#!/bin/bash
# Stage-1 b_z bound survey: 6 planets x 2 parts + the WASP-39b guard test, one core each.
cd /home/imalsky/VULCAN_Project/vulcan-retrieval || exit 1
unset PYTHONSAFEPATH VULCAN3_SOLVER VULCAN3_CHEM_RHS XLA_FLAGS
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
PY=/home/imalsky/VULCAN_Project/.venv/bin/python
S=scratch/co_bound
core=8
for p in toi1130b wasp107b wasp39b hd209458b wasp17b tres4b; do
  for k in 0 1; do
    taskset -c $core $PY $S/co_bound.py runs/survey/${p}_all.yaml $S/res/${p}_p$k.json --part $k/2 > $S/logs/${p}_p$k.log 2>&1 &
    core=$((core+1))
  done
done
taskset -c $core $PY $S/co_bound.py runs/survey/wasp39b_all.yaml $S/res/wasp39b_extra.json --extra > $S/logs/wasp39b_extra.log 2>&1 &
wait
echo done > $S/logs/DONE
