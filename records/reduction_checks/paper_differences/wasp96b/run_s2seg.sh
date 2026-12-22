#!/bin/bash
# run_s2seg.sh ENV DET S1NAME OUTNAME OPTIONS CPUS
set -euo pipefail
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/wasp96b
taskset -c $6 /scratch/imalsky/w96on/$1/bin/python -I s2_seg.py $2 $3 $4 "$5"
