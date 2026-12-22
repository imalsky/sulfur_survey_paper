#!/bin/bash
set -uo pipefail
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2
D=$H/logs/r4; mkdir -p $D
run() { local c=$1 n=$2; shift 2; OMP_NUM_THREADS=$n MKL_NUM_THREADS=$n OPENBLAS_NUM_THREADS=$n NUMEXPR_NUM_THREADS=$n NCPU_EUREKA=$n taskset -c $c /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $H/hp1_r4.py "$@"; }
free=$(quota -w -s | awk '$1=="/dev/sda1"{print $3-$2}'); [ "$free" -lt 25 ] && { echo "low disk $free" > $D/failed; exit 1; }
run 8-15 8 s1 > $D/s1.log 2>&1 || { date > $D/failed; exit 1; }
run 8-15 8 s2 noflat > $D/s2.log 2>&1 || { date > $D/failed; exit 1; }
rm -rf $H/hp1_glbsoff/Stage1
( run 8-11 4 s3 ours noflat > $D/s3_ours.log 2>&1 && run 8-11 4 s4 ours_noflat ours > $D/s4_ours.log 2>&1 && date > $D/ours.done ) &
( run 12-15 4 s3 theirs noflat > $D/s3_theirs.log 2>&1 && run 12-15 4 s4 theirs_noflat ours > $D/s4_theirs.log 2>&1 && date > $D/theirs.done ) &
wait
rm -rf $H/hp1_glbsoff/Stage2_noflat
date > $D/all.done
