#!/bin/bash
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
unset PYTHONSAFEPATH
P=/home/imalsky/VULCAN_Project/.venv/bin/python
D=scratch/start_dependence; O=$D/out
taskset -c 11 $P $D/s2_redo.py $D/case/toi1130b_all.yaml $D/cfg/toi1130b_evo2.yaml 20 s2 $O/r6_20_s2redo.npz > $D/logs/r6_20_s2redo.log 2>&1
touch $D/logs/DONE_R6
