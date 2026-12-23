#!/bin/bash
# usage: run_scan.sh TREE CPUS VAR [VAR ...]: Stage 3 (Eureka! 1.4, r9/hp1_r9.py) on TREE/Stage2_noflat for each
# variant, white curve to r9/white/<TREE>_<VAR>.h5, then the Stage 3 output is deleted. Waits for the v1.3 run first.
set -uo pipefail
TREE=$1; CPUS=$2; shift 2
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2
until [ -e $H/logs/r8_hp1_v13/all.done ] || [ -e $H/logs/r8_hp1_v13/failed ]; do sleep 30; done
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=5 MKL_NUM_THREADS=5 OPENBLAS_NUM_THREADS=5 NUMEXPR_NUM_THREADS=5 NCPU_EUREKA=5
export HP1_TOP=$H/$TREE
D=$H/logs/r9_$TREE; mkdir -p $D
PY="taskset -c $CPUS /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
for v in "$@"; do
  [ -e $D/$v.done ] && continue
  $PY $H/r9/hp1_r9.py s3 $v noflat > $D/s3_$v.log 2>&1 || { echo "s3 $v" >> $D/failed; continue; }
  sd=$(ls $HP1_TOP/Stage3_${v}_noflat/S3_*/ap*/*SpecData.h5)
  $PY $H/r9/s3white.py $sd $H/r9/white/${TREE}_$v.h5 >> $D/s3_$v.log 2>&1 || { echo "white $v" >> $D/failed; continue; }
  rm -rf $HP1_TOP/Stage3_${v}_noflat
  date > $D/$v.done
done
rm -rf $HP1_TOP/Stage2_noflat
date > $D/all.done
