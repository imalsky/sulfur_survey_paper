#!/bin/bash
# run.sh SCRIPT ARGS: the folder's Python on its four CPUs, isolated
export OMP_NUM_THREADS=${NT:-2} OPENBLAS_NUM_THREADS=${NT:-2} MKL_NUM_THREADS=${NT:-2} MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
exec nice -n 10 taskset -c 46-49 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s "$@"
