#!/bin/bash
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
unset PYTHONSAFEPATH
P=/home/imalsky/VULCAN_Project/.venv/bin/python
D=scratch/start_dependence; O=$D/out; S=$D/spec_eval_eager.py
taskset -c 10 $P $S $D/case/wasp107b_all.yaml $D/spec_wasp107b.txt $O/p_22_s2.npz $O/p_22_cold.npz $O/p_22_mid.npz > $D/logs/spec_wasp107b.log 2>&1 &
taskset -c 11 $P $S $D/case/toi1130b_all.yaml $D/spec_toi1130b_000_003.txt $O/p_17_s2.npz $O/p_17_cold.npz $O/r2_17_mid_ff.npz $O/p_12_s2.npz $O/p_12_cold.npz > $D/logs/spec_toi1130b_000_003.log 2>&1 &
taskset -c 12 $P $S $D/case/toi1130b_all.yaml $D/spec_toi1130b_005.txt $O/p_20_s2.npz $O/p_20_cold.npz > $D/logs/spec_toi1130b_005.log 2>&1 &
taskset -c 8 $P $S $D/case/toi1130b_all.yaml $D/spec_toi1130b_002.txt $O/p_14_s2.npz $O/p_14_cold.npz $O/r2_14_s2_prod.npz $O/r2_14_cold_prod.npz > $D/logs/spec_toi1130b_002.log 2>&1 &
wait
touch $D/logs/DONE_SPEC3
