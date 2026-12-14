#!/bin/bash
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
unset PYTHONSAFEPATH
P=/home/imalsky/VULCAN_Project/.venv/bin/python; D=scratch/start_dependence
r() { taskset -c $1 $P $D/s100_rtc.py runs/survey/$2_all.yaml $3 > $D/logs/s100/$2_$3_rtc.log 2>&1; }
(r 26 hatp12b 1; r 26 hatp12b 2; r 26 hatp12b 3) &
(r 28 toi1130b 0; r 28 wasp17b 0; r 28 wasp17b 1; r 28 wasp17b 2) &
wait
touch $D/logs/DONE_RTC1
