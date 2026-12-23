#!/bin/bash
# usage: run_112.sh TREE CPUS PYTHON CONTEXT   their stock replica in another Eureka!/jwst/CRDS: Stage 1 once, Stage 2
# noflat and flat (their stated Stage 2), their Stage 3 (no repairs) on each, then our Stage 4 (Eureka! 1.4) on each.
set -uo pipefail
TREE=$1; CPUS=$2; PY=$3; CTX=$4; NC=${NC:-8}
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=$CTX
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=$NC MKL_NUM_THREADS=$NC OPENBLAS_NUM_THREADS=$NC NUMEXPR_NUM_THREADS=$NC NCPU_EUREKA=$NC
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2
export HP1_TOP=$H/$TREE
D=$H/logs/r8_$TREE; mkdir -p $D $HP1_TOP/uncal
lowdisk() { free=$(quota -w -s | awk '$1=="/dev/sda1"{print $3-$2}'); [ "$free" -lt 26 ] && { echo "low disk $free GB before $1" >> $D/failed; return 0; }; return 1; }

SRC=/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HAT-P-1b/uncal
for f in $SRC/*nrs2_uncal.fits; do [ -e $HP1_TOP/uncal/$(basename $f) ] || ln -s $f $HP1_TOP/uncal/; done
P="taskset -c $CPUS $PY -E -s $H/r8/hp1_v112.py"
[ -d $HP1_TOP/Stage1 ] || { echo "no Stage1" >> $D/failed; exit 1; }
for v in noflat flat; do
  lowdisk s2_$v && exit 1
  $P s2 $v > $D/s2_$v.log 2>&1 || echo "s2 $v" >> $D/failed
done
rm -rf $HP1_TOP/Stage1
for v in noflat flat; do
  [ -d $HP1_TOP/Stage2_$v ] || continue
  $P s3 $v > $D/s3_$v.log 2>&1 || { echo "s3 $v" >> $D/failed; continue; }
  rm -rf $HP1_TOP/Stage2_$v
  taskset -c $CPUS /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $H/hp1_r7.py s4 theirs_norep_$v ours > $D/s4_$v.log 2>&1 || { echo "s4 $v" >> $D/failed; continue; }
  date > $D/$v.done
done
date > $D/all.done
