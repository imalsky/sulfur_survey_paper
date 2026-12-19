#!/bin/bash
# run_variants.sh "NAME:ARGS" ...   (NAME a folder under work/ holding uncal/)
set -Eeuo pipefail
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1
M=$W/markers; mkdir -p $M
for spec in "$@"; do
  v=${spec%%:*}; args=${spec#*:}
  rm -f $M/$v.DONE $M/$v.FAILED
  rm -rf $W/work/$v/out $W/work/$v/dump
  cd $W/work/$v
  if taskset -c 78,79 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $W/run_steps.py $W/work/$v $args > $W/work/$v.log 2>&1; then
    date > $M/$v.DONE
  else
    date > $M/$v.FAILED
  fi
done
