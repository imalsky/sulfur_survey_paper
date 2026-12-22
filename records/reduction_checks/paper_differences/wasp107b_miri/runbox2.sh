#!/bin/bash
# runbox.sh NAME CPUS STAGES(12|34)...   Stages with the production Eureka! code of the sandbox
set -uo pipefail
v=$1; CPUS=$2; what=$3; O=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107miri; PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
root=$O/box/$v; D=$root/code/reduction_pipeline; T=WASP-107b_MIRI_LRS; top=$root/data/inhouse_reductions/$T
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap TMPDIR=/home/imalsky/tmp MPLBACKEND=Agg OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2
rm -f $root/DONE $root/FAILED; cd $D
fail() { echo "FAILED $1"; touch $root/FAILED; exit 1; }
u=$(quota -w | awk '/sda1/{print int($2/1048576)}'); [ $((500-u)) -lt 35 ] && fail quota
case $what in *1*) taskset -c $CPUS $PY -E -s $O/${S1PY:-s1_over.py} $D $T mirimage || fail s1; taskset -c $CPUS $PY -E -s $D/reduce.py $T mirimage stage 2 || fail s2; find $top/mirimage/Stage1 -name "*rateints.fits" -delete;; esac
taskset -c $CPUS $PY -E -s $D/reduce.py $T mirimage stage 3 || fail s3
[ "${KEEP:-0}" = 1 ] || find $top/mirimage/Stage2 -name "*calints.fits" -delete
taskset -c $CPUS $PY -E -s $D/reduce.py $T mirimage s4 pub || fail s4
touch $root/DONE
