#!/bin/bash
set -uo pipefail
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1030.pmap TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
one() { taskset -c $1 /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107miri/env185/bin/python -E -s /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107miri/s12_185.py $2 /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107miri/rate185 > /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107miri/logs/s185_$(basename $2 .fits).log 2>&1; }
U=(/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-107b_MIRI_LRS/uncal/*uncal.fits)
one 55 ${U[0]} || { touch /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107miri/S185_FAILED; exit 1; }
for c in 0 1 2 3 4; do ( i=$((1+c)); while [ $i -lt ${#U[@]} ]; do one $((55+c)) ${U[$i]}; i=$((i+5)); done ) & done; wait
[ $(ls /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107miri/rate185/*calints.fits | wc -l) = ${#U[@]} ] && touch /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107miri/S185_DONE || touch /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107miri/S185_FAILED
