#!/bin/bash
# exoTEDRF 2.3.0 Stage 1, both detectors in turn, pinned to CPUs 48-55
set -uo pipefail
R=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/wasp96b_gap/round2
export TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 NUMEXPR_NUM_THREADS=8 MPLBACKEND=Agg
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
mkdir -p $R/out
for D in nrs1 nrs2; do
  taskset -c 48-55 /scratch/imalsky/w96gap2/env/bin/python -I $R/s1_exotedrf230.py $D nominal,artmask > $R/out/s1_$D.log 2>&1
  echo $? > $R/out/s1_$D.done
done
