#!/bin/bash
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
unset PYTHONSAFEPATH
P=/home/imalsky/VULCAN_Project/.venv/bin/python; D=scratch/start_dependence; C=$D/cfg/wasp39b_100bar_c20k.yaml; S=runs/survey/wasp39b_all.yaml
run() { taskset -c $1 $P $D/s100.py cont $S $2 $3 $C > $D/logs/s100/wasp39b_$2_$3_cont.log 2>&1; }
waitrt() { until [ -e $D/s100/wasp17b_all_$1_rt.npz ] || grep -q Traceback $D/logs/s100/wasp17b_$1_rt.log; do sleep 20; done; }
run 22 2 s1s2 &
run 30 2 cold &
(waitrt 0; run 31 0 s1s2) &
(waitrt 1; run 20 0 cold) &
wait
touch $D/logs/DONE_W39CONT
