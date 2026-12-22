#!/bin/bash
export CRDS_PATH=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/crds1093 CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1093.pmap
export OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 TMPDIR=/home/imalsky/tmp
taskset -c 46-48 /home/imalsky/VULCAN_Project/.eureka-env-jwst1122/bin/python -E -s /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/scripts/j1122_refpix.py
echo done > /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/logs/j1122.done
