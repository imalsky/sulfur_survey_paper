#!/bin/bash
O=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
taskset -c 36 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $O/process_opt.py F322W2 /home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD189733b_F322W2/uncal/jw01633004001_04103_00001-seg001_nrcalong_uncal.fits $O/outopt322
