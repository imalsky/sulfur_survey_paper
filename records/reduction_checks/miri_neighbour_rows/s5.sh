#!/bin/bash
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_rows
cores=(28 29 30 31 44 45 46 47 48 49); i=0
for p in HD209458b WASP-107b HAT-P-12b WASP-39b WASP-80b; do for a in prod only; do
 taskset -c ${cores[$i]} /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $W/s5ch.py $a ${p}_MIRI_LRS > $W/s5_${a}_$p.log 2>&1 &
 i=$((i+1)); done; done; wait; date > $W/s5.done
