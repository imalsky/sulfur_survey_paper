#!/bin/bash
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
unset PYTHONSAFEPATH
P=/home/imalsky/VULCAN_Project/.venv/bin/python
D=scratch/start_dependence; O=$D/out
taskset -c 9 $P $D/s2_redo.py $D/case/toi1130b_all.yaml $D/cfg/toi1130b_drift01.yaml 20 s2 $O/r7_20_s2_drift.npz > $D/logs/r7_20_s2_drift.log 2>&1 &
taskset -c 10 $P $D/cont.py $D/case/toi1130b_all.yaml $D/cfg/toi1130b_drift01.yaml 14 coldcheck $O/r7_14_cold_drift.npz > $D/logs/r7_14_cold_drift.log 2>&1 &
taskset -c 11 $P $D/cont.py $D/case/wasp107b_all.yaml $D/cfg/w107b_drift01.yaml 22 coldcheck $O/r7_22_cold_drift.npz > $D/logs/r7_22_cold_drift.log 2>&1 &
taskset -c 12 $P $D/cont.py $D/case/toi1130b_all.yaml $D/cfg/toi1130b_drift01.yaml 17 coldcheck $O/r7_17_cold_drift.npz > $D/logs/r7_17_cold_drift.log 2>&1 &
taskset -c 13 $P $D/s2_redo.py $D/case/toi1130b_all.yaml $D/cfg/toi1130b_drift01.yaml 14 s2 $O/r7_14_s2_drift.npz > $D/logs/r7_14_s2_drift.log 2>&1 &
wait
touch $D/logs/DONE_R7
