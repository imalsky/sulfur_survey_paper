#!/bin/bash
# usage: run_r6.sh TREE CPUS "S1_SET" S3VAR [S3VAR ...]   (env KEEP_S2=1 keeps Stage 2; UNCAL_DIR overrides the raw files)
set -uo pipefail
TREE=$1; CPUS=$2; export S1_SET=$3; shift 3
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=6 MKL_NUM_THREADS=6 OPENBLAS_NUM_THREADS=6 NUMEXPR_NUM_THREADS=6 NCPU_EUREKA=6
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2
export HP1_TOP=$H/$TREE
D=$H/logs/r6_$TREE; mkdir -p $D $HP1_TOP/uncal
free=$(quota -w -s | awk '$1=="/dev/sda1"{print $3-$2}'); [ "$free" -lt 25 ] && { echo "low disk $free" > $D/failed; exit 1; }
SRC=${UNCAL_DIR:-/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HAT-P-1b/uncal}
for f in $SRC/*nrs2_uncal.fits; do [ -e $HP1_TOP/uncal/$(basename $f) ] || ln -s $f $HP1_TOP/uncal/; done
P="taskset -c $CPUS /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $H/hp1_r7.py"
if [ ! -e $D/s2.done ]; then
  $P s1 > $D/s1.log 2>&1 || { date > $D/failed; exit 1; }
  $P s2 noflat > $D/s2_noflat.log 2>&1 || { date > $D/failed; exit 1; }
  rm -rf $HP1_TOP/Stage1
  date > $D/s2.done
fi
for v in "$@"; do
  $P s3 $v noflat > $D/s3_$v.log 2>&1 || { echo "s3 $v" >> $D/failed; continue; }
  $P s4 ${v}_noflat ${S4VAR:-ours} > $D/s4_$v.log 2>&1 || { echo "s4 $v" >> $D/failed; continue; }
  date > $D/$v.done
done
[ "${KEEP_S2:-0}" = 1 ] || rm -rf $HP1_TOP/Stage2_noflat
date > $D/all.done
