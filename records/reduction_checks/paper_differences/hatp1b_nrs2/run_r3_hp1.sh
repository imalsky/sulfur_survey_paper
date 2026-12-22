#!/bin/bash
set -uo pipefail
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
S=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2
D=$S/logs/r3; mkdir -p $D
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $S/hp1_r3.py"
run8() { OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 NUMEXPR_NUM_THREADS=8 NCPU_EUREKA=8 taskset -c 8-15 $PY "$@"; }
run4() { local c=$1; shift; OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4 NCPU_EUREKA=4 taskset -c $c $PY "$@"; }
if [ ! -e $D/s1.done ]; then run8 s1 > $D/s1.log 2>&1 || { echo FAIL > $D/s1.failed; exit 1; }; date > $D/s1.done; fi
run8 s2 noflat > $D/s2_noflat.log 2>&1 || exit 1
run8 s2 flat > $D/s2_flat.log 2>&1 || exit 1
date > $D/s2.done
rm -rf $S/hp1/Stage1
laneA() { for a in "theirs_norep noflat" "theirs_bghw3 noflat" "theirs flat" "theirs_norep_bghw3 flat"; do
  set -- $a; run4 8-11 s3 $1 $2 > $D/s3_$1_$2.log 2>&1 && date > $D/s3_$1_$2.done || date > $D/s3_$1_$2.failed; done; }
laneB() { for a in "theirs_bghw4 noflat" "ours_norep noflat" "theirs_norep_bghw4 flat" "ours flat"; do
  set -- $a; run4 12-15 s3 $1 $2 > $D/s3_$1_$2.log 2>&1 && date > $D/s3_$1_$2.done || date > $D/s3_$1_$2.failed; done; }
laneA & laneB & wait
date > $D/s3_all.done
