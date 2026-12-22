#!/bin/bash
# run_s1seg.sh ENV(env|env21) DET NAME OPTIONS CPUS
set -euo pipefail
ENV=$1; DET=$2; NAME=$3; OPTS=$4; CPUS=$5
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/wasp96b
taskset -c $CPUS /scratch/imalsky/w96on/$ENV/bin/python -I s1_seg.py $DET $NAME "$OPTS"
touch /scratch/imalsky/w96on/s1/$NAME/$DET.done
