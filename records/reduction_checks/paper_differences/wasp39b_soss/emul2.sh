#!/bin/bash
set -uo pipefail
S=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/soss
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1293.pmap TMPDIR=/home/imalsky/tmp
P="/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python -E -s $S/emul2.py"
taskset -c 50-63 $P 50,57 bg ctl:noint,badpix
taskset -c 50-63 $P 50,57 full oof
taskset -c 50-63 $P 50 jump
touch $S/emul/ALL_DONE
