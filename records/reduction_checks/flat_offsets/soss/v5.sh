#!/bin/bash
set -uo pipefail
S=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/flat_offsets/soss; W=$S/var/V5_ers_order_box25
PY=/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1293.pmap TMPDIR=/home/imalsky/tmp
u=$(quota -s | awk '/sda1/{print $2}' | tr -d 'G'); [ $((500-u)) -lt 40 ] && { echo GUARD; exit 2; }
taskset -c 56 $PY -E -s $S/var_part.py part $S/V5_ers_order_box25.yaml 2 $W > $S/logs/V5_2.log 2>&1 && \
taskset -c 56 $PY -E -s $S/var_part.py part $S/V5_ers_order_box25.yaml 3 $W > $S/logs/V5_3.log 2>&1 && touch $S/var/V5.DONE || touch $S/var/V5.FAILED
rm -f $W/pipeline_outputs_directory/Stage2/*badpixstep.fits
