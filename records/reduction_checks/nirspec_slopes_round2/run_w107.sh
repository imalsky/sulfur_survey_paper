#!/bin/bash
set -uo pipefail
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
P="taskset -c 61-64 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nirspec_slopes/w107_replica.py"
D=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nirspec_slopes/logs
$P s1 || exit 1; date > $D/w107_s1.done
rm -rf /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nirspec_slopes/w107/Stage1/*/*_ramp.fits
$P s2 noflat || exit 1
rm -rf /scratch/imalsky/nirspec_slopes_w107/Stage1/*
$P s3 ours noflat || exit 1
$P s4 ours_noflat ours || exit 1
date > $D/w107_s4.done
