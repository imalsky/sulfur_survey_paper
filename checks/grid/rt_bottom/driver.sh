#!/bin/bash
# Runs measure.py on one CPU; writes done.marker with the exit code, success or failure.
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
unset PYTHONSAFEPATH
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
export TMPDIR=/home/imalsky/tmp
taskset -c 29 /home/imalsky/VULCAN_Project/.venv/bin/python scratch/rt_bottom/measure.py
echo $? > scratch/rt_bottom/done.marker
