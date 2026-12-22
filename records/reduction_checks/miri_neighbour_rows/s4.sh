#!/bin/bash
set -uo pipefail
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_rows
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
c=44
for arm in prod only none; do for v in sci pub; do
 ( cd $W/$arm/code/reduction_pipeline
   for p in HAT-P-12b HD209458b WASP-107b WASP-39b WASP-80b; do
     taskset -c $c $PY -E -s reduce.py ${p}_MIRI_LRS mirimage s4 $v > $W/s4_${arm}_${p}_$v.log 2>&1; echo "$arm $p $v exit $?"
   done ) &
 c=$((c+1)); done; done; wait
