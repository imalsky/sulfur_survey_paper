#!/bin/bash
set -uo pipefail
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2
D=$H/logs/r5; mkdir -p $D
run() { local c=$1 n=$2; shift 2; OMP_NUM_THREADS=$n MKL_NUM_THREADS=$n OPENBLAS_NUM_THREADS=$n NUMEXPR_NUM_THREADS=$n NCPU_EUREKA=$n taskset -c $c /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $H/hp1_r5.py "$@"; }
( run 8-10 3 s3 ours noflat > $D/s3_noflat.log 2>&1 && run 8-10 3 s4 ours_noflat ours > $D/s4_noflat.log 2>&1 && date > $D/noflat.done ) &
( run 11-13 3 s3 ours hybrid > $D/s3_hybrid.log 2>&1 && run 11-13 3 s4 ours_hybrid ours > $D/s4_hybrid.log 2>&1 && date > $D/hybrid.done ) &
wait
date > $D/s34.done
