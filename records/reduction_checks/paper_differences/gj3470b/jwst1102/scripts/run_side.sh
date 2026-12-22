#!/bin/bash
E=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/gj3470b_e2e
export CRDS_PATH=$E/crds1093 CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1093.pmap
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
$E/env1102/bin/python -I $E/scripts/j1102_sidecheck.py 1 > $E/logs/sidecheck.log 2>&1
echo done > $E/logs/sidecheck.done
