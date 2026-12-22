#!/bin/bash
# Reruns the variants with step-level kwargs (V1, V2, V6, V7) through var_part.py, after stage23.sh ends. Cores 56-59.
set -uo pipefail
S=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/flat_offsets/soss
PY=/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1293.pmap TMPDIR=/home/imalsky/tmp
guard() { u=$(quota -s 2>/dev/null | awk '/sda1/{print $2}' | tr -d 'G'); free=$((500 - u)); echo "$(date +%T) free ${free}G"; [ "$free" -lt 40 ] && { echo GUARD; exit 2; }; return 0; }
for i in $(seq 1 120); do [ -e $S/S23_DONE ] && break; sleep 30; done
[ -e $S/S23_DONE ] || { echo "timeout waiting for stage23"; exit 1; }
one() {
  n=$1; c=$2; W=$S/var/$n; rm -f $S/var/$n.FAILED
  guard
  taskset -c $c $PY -E -s $S/var_part.py part $S/$n.yaml 2 $W > $S/logs/${n}_2.log 2>&1 && \
  taskset -c $c $PY -E -s $S/var_part.py part $S/$n.yaml 3 $W > $S/logs/${n}_3.log 2>&1 && touch $S/var/$n.DONE || touch $S/var/$n.FAILED
  rm -f $W/pipeline_outputs_directory/Stage2/*badpixstep.fits
  return 0
}
one V1_ers_region 56 & one V2_ers_order 57 & one V6_scale_x1.0107 58 & one V7_scale_0.909 59 & wait
touch $S/S23B_DONE
