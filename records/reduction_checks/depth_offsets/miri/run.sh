#!/bin/bash
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp MPLBACKEND=Agg
exec taskset -c ${CPU:-58} /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s "$@"
