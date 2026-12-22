#!/bin/bash
# usage: run_cache.sh CPU SEG [SEG ...]   jwst 1.10.2 Stage 1 caches, one segment at a time on one CPU list
CPUS=$1; shift
E=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/gj3470b_e2e
export CRDS_PATH=$E/crds1093 CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1093.pmap
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
mkdir -p $E/logs
for s in "$@"; do
  [ -f $E/cache/j1102_444/seg00$s.done ] && continue
  free=$(quota -w | awk 'END{print int(($3-$2)/1048576)}')
  if [ "$free" -lt 25 ]; then echo "home free $free GB < 25: stop" >> $E/logs/cache444.fail; exit 1; fi
  taskset -c $CPUS $E/env1102/bin/python -I $E/scripts/j1102_444_cache.py $s > $E/logs/cache444_seg00$s.log 2>&1 || echo "seg $s failed" >> $E/logs/cache444.fail
done
echo done > $E/logs/cache444_$(echo $@ | tr ' ' '_').done
