#!/bin/bash
set -Eeuo pipefail
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1
rm -f $W/DONE $W/FAILED
trap 'date > $W/FAILED' ERR
for v in orig inj; do
  rm -rf $W/work/$v/out $W/work/$v/dump
  cd $W/work/$v
  taskset -c 78,79 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $W/run_steps.py $W/work/$v > $W/work/$v.log 2>&1
done
date > $W/DONE
