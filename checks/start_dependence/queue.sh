#!/bin/bash
# Run the lines of QUEUE (one shell command each) on cores 20-31, one worker per core; touch logs/DONE_<NAME> at the end.
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
unset PYTHONSAFEPATH
D=scratch/start_dependence; Q=$1; NAME=$2
worker() {
  while true; do
    line=$(flock $Q.lock bash -c "head -n 1 $Q; sed -i 1d $Q")
    [ -z "$line" ] && break
    taskset -c $1 bash -c "$line"
  done
}
for c in $(seq 20 31); do worker $c & done
wait
touch $D/logs/DONE_$NAME
