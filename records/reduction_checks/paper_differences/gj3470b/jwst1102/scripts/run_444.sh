#!/bin/bash
# usage: run_444.sh CPUS SEG [SEG ...]   F444W: jwst 1.10.2 Stage 1 cache (1535 refs forced), then the F444W arms,
# then the cache npz is deleted. One segment at a time.
CPUS=$1; shift
E=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/gj3470b_e2e
export CRDS_PATH=$E/crds1093 CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1093.pmap
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
mkdir -p $E/logs
cd $E/scripts
for s in "$@"; do
  if [ ! -f $E/spectra/j1102_444/seg00$s.npz ]; then
    if [ ! -f $E/cache/j1102_444/seg00$s.done ]; then
      free=$(quota -w | awk 'END{print int(($3-$2)/1048576)}')
      if [ "$free" -lt 25 ]; then echo "home free $free GB < 25: stop" >> $E/logs/run444.fail; exit 1; fi
      taskset -c $CPUS $E/env1102/bin/python -I $E/scripts/j1102_444_cache.py $s > $E/logs/cache444_seg00$s.log 2>&1 || { echo "cache seg $s failed" >> $E/logs/run444.fail; continue; }
    fi
    taskset -c $CPUS $PY arms444.py $s > $E/logs/arms444_seg00$s.log 2>&1 || { echo "arms seg $s failed" >> $E/logs/run444.fail; continue; }
  fi
  [ -f $E/spectra/j1102_444/seg00$s.npz ] && rm -f $E/cache/j1102_444/seg00$s.npz
done
echo done > $E/logs/run444_$(echo $@ | tr ' ' '_').done
