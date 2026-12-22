#!/bin/bash
set -euo pipefail
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
P="taskset -c 61-64 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nirspec_slopes/hp1_replica.py"
D=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nirspec_slopes/logs
$P s1; date > $D/hp1_s1.done
$P s2 noflat
$P s2 flat
date > $D/hp1_s2.done
$P s3 theirs noflat; date > $D/hp1_s3_theirs.done
$P s3 ours noflat; date > $D/hp1_s3_ours.done
