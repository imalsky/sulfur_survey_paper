#!/bin/bash
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
unset PYTHONSAFEPATH
P=/home/imalsky/VULCAN_Project/.venv/bin/python
D=scratch/start_dependence; O=$D/out; C=$D/cfg/toi1130b_100bar_c20k.yaml; T=runs/survey/toi1130b_all.yaml
run() { taskset -c $1 $P $D/cont.py $T $C $2 $3 $O/r5_$4.npz --start $O/r3start_$4.npz > $D/logs/r5_$4.log 2>&1; }
run 9 14 s2 14_s1s2 &
run 13 14 cold 14_cold &
run 15 12 s2 12_s1s2 &
run 16 12 cold 12_cold &
run 17 17 cold 17_cold &
run 18 20 s2 20_s1s2 &
run 19 20 cold 20_cold &
wait
touch $D/logs/DONE_R5
