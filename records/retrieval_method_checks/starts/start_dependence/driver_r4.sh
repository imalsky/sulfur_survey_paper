#!/bin/bash
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
unset PYTHONSAFEPATH
P=/home/imalsky/VULCAN_Project/.venv/bin/python
D=scratch/start_dependence; O=$D/out
taskset -c 9 $P $D/cont.py $D/case/toi1130b_all.yaml $D/cfg/toi1130b_c600f5.yaml 20 s2 $O/r4_20_s2_fine.npz > $D/logs/r4_20_s2_fine.log 2>&1 &
taskset -c 16 $P $D/cont.py $D/case/toi1130b_all.yaml $D/cfg/toi1130b_c600f5.yaml 20 cold $O/r4_20_cold_fine.npz > $D/logs/r4_20_cold_fine.log 2>&1 &
wait
touch $D/logs/DONE_R4
