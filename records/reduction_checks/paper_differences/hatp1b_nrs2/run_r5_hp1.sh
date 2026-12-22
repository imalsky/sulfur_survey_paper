#!/bin/bash
set -uo pipefail
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=6 MKL_NUM_THREADS=6 OPENBLAS_NUM_THREADS=6 NUMEXPR_NUM_THREADS=6 NCPU_EUREKA=6
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2
D=$H/logs/r5; mkdir -p $D
free=$(quota -w -s | awk '$1=="/dev/sda1"{print $3-$2}'); [ "$free" -lt 25 ] && { echo "low disk $free" > $D/failed; exit 1; }
P="taskset -c 8-13 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $H/hp1_r5.py"
$P s1 > $D/s1.log 2>&1 || { date > $D/failed; exit 1; }
$P s2 noflat > $D/s2_noflat.log 2>&1 || { date > $D/failed; exit 1; }
$P s2 flat > $D/s2_flat.log 2>&1 || { date > $D/failed; exit 1; }
rm -rf $H/hp1_flat/Stage1
date > $D/s2.done
