#!/bin/bash
# usage: run_arms.sh CPUS   Stage 3 arms (arms3.py, arms3b.py, copied from item3) on each jwst 1.10.2 cache as it
# appears (bounded wait); the cache npz is deleted once both arm files exist.
CPUS=$1
E=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/gj3470b_e2e
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
cd $E/scripts
SEGS=${SEGS:-1 2 3 4 5 6 7 8 9}
for s in $SEGS; do
  n=0; while [ ! -f $E/cache/j1102/seg00$s.done ] && [ $n -lt 240 ]; do sleep 30; n=$((n+1)); done
  [ -f $E/cache/j1102/seg00$s.done ] || { echo "seg $s: cache missing" >> $E/logs/arms.fail; continue; }
  [ -f $E/spectra/j1102/seg00$s.npz ] || taskset -c $CPUS $PY arms3.py j1102 $s > $E/logs/arms3_seg00$s.log 2>&1 || echo "arms3 seg $s failed" >> $E/logs/arms.fail
  [ -f $E/spectra/j1102_b/seg00$s.npz ] || taskset -c $CPUS $PY arms3b.py j1102 $s > $E/logs/arms3b_seg00$s.log 2>&1 || echo "arms3b seg $s failed" >> $E/logs/arms.fail
  [ -f $E/spectra/j1102/seg00$s.npz ] && [ -f $E/spectra/j1102_b/seg00$s.npz ] && rm -f $E/cache/j1102/seg00$s.npz
done
echo done > $E/logs/arms.done
