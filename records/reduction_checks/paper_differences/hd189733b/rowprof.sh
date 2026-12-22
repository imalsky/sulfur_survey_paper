#!/bin/bash
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
taskset -c $1 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/rowprof.py /home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD189733b_F322W2/uncal/jw01633004001_04103_00001-seg$2_nrcalong_uncal.fits
