#!/bin/bash
# run_eu.sh DET STAGE NAME INPUTDIR CPUS NCPU [KEY=VALUE ...]
set -euo pipefail
DET=$1; STAGE=$2; NAME=$3; IN=$4; CPUS=$5; N=$6; shift 6
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=$N MKL_NUM_THREADS=$N OPENBLAS_NUM_THREADS=$N NUMEXPR_NUM_THREADS=$N MPLBACKEND=Agg
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/wasp96b
exec taskset -c $CPUS /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s eu_run.py $DET $STAGE $NAME $IN $N "$@"
