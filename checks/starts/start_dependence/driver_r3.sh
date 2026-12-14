#!/bin/bash
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
unset PYTHONSAFEPATH
P=/home/imalsky/VULCAN_Project/.venv/bin/python
D=scratch/start_dependence; O=$D/out
git -C /home/imalsky/VULCAN_Project/vulcan-forward log -1 --format=%h > $D/logs/r3_engine_state.txt
git -C /home/imalsky/VULCAN_Project/vulcan-forward diff > $D/logs/r3_engine_diff.patch
c=12
for task in 14 17 20 12; do
  for route in s1s2 cold; do
    taskset -c $c $P $D/r3b_100bar.py $task $route $O/r3_${task}_${route}.npz > $D/logs/r3_${task}_${route}.log 2>&1 &
    c=$((c+1))
  done
done
wait
touch $D/logs/DONE_R3B
