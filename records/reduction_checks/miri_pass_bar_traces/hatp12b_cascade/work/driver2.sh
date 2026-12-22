#!/bin/bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MPLBACKEND=Agg
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/work
exec taskset -c 44-55 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s run_tests.py /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/work/out_v2c 60 12 cpm
