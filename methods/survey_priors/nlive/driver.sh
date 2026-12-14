#!/bin/bash
# Runs each line of the job file (D n_live seed out sd_narrow) on one core of the CPU list, single-threaded.
set -u
cd /home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_priors/nlive
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
JOBS=$1
CPUS=$2
NPAR=$3
cat "$JOBS" | xargs -P "$NPAR" -L 1 bash -c 'taskset -c '"$CPUS"' /home/imalsky/VULCAN_Project/.venv/bin/python standin.py "$@" > /dev/null 2>> err.log' _
echo done > "$JOBS.done"
