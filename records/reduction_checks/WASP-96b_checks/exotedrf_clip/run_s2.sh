#!/bin/bash
# usage: run_s2.sh DET S1VAR S2MASK PCA BASE NAME [DET S1VAR S2MASK PCA BASE NAME ...]  (sequential)
set -uo pipefail
R=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/wasp96b_gap/round2
export TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 NUMEXPR_NUM_THREADS=8 MPLBACKEND=Agg
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
while [ $# -ge 6 ]; do
  taskset -c 48-55 /scratch/imalsky/w96gap2/env/bin/python -I $R/s2_exotedrf230.py $1 $2 $3 $4 $5 $6 > $R/out/s2_$6_$1.log 2>&1
  echo $? > $R/out/s2_$6_$1.done
  rm -rf /scratch/imalsky/w96gap2/s2tmp_$1_$6
  shift 6
done
