#!/bin/bash
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
unset PYTHONSAFEPATH
P=/home/imalsky/VULCAN_Project/.venv/bin/python
D=scratch/start_dependence; O=$D/out

taskset -c 11 $P $D/spec_eval.py $D/case/toi1130b_all.yaml $D/spec_toi1130b.txt $O/p_17_s2.npz $O/p_17_cold.npz $O/r2_17_mid_ff.npz $O/p_20_s2.npz $O/p_20_cold.npz $O/p_12_s2.npz $O/p_12_cold.npz > $D/logs/spec_toi1130b.log 2>&1 &
wait
touch $D/logs/DONE_SPEC1b
