#!/bin/bash
# Group-level hxrg-ref-pixel arm (stage1_hxrg.py) for GJ 3470b F322W2: Stage 1 cache on cores 46-48, then the
# Stage 3 arms (arms3.py) on core 49 as each segment's cache appears; each cache segment is deleted after its arms.
# usage: run_hxrg.sh TAG   (hxrgB or hxrgT)
TAG=$1
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export CRDS_READONLY_CACHE=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
ITEM=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
cd $ITEM/scripts
(
  export OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 NUMEXPR_NUM_THREADS=3
  for s in 1 2 3 4 5 6 7 8 9; do
    [ -f $ITEM/cache/$TAG/seg00$s.done ] && continue
    free=$(quota -w | awk 'END{print int(($3-$2)/1048576)}')
    if [ "$free" -lt 25 ]; then echo "home free $free GB < 25: stop" >> $ITEM/logs/cache_$TAG.fail; break; fi
    taskset -c 46-48 $PY stage1_hxrg.py $TAG $s >> $ITEM/logs/cache_$TAG.log 2>&1 || echo "seg $s failed" >> $ITEM/logs/cache_$TAG.fail
  done
  echo done > $ITEM/logs/cache_$TAG.done
) &
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p $ITEM/spectra/$TAG
for s in 1 2 3 4 5 6 7 8 9; do
  [ -f $ITEM/spectra/$TAG/seg00$s.npz ] && continue
  n=0; while [ ! -f $ITEM/cache/$TAG/seg00$s.done ] && [ ! -f $ITEM/logs/cache_$TAG.done ] && [ $n -lt 120 ]; do sleep 30; n=$((n+1)); done
  [ -f $ITEM/cache/$TAG/seg00$s.done ] || { echo "seg $s: cache missing" >> $ITEM/logs/arms_$TAG.fail; continue; }
  taskset -c 49 $PY arms3.py $TAG $s >> $ITEM/logs/arms_$TAG.log 2>&1 && rm -f $ITEM/cache/$TAG/seg00$s.npz || echo "seg $s arms failed" >> $ITEM/logs/arms_$TAG.fail
done
wait
echo done > $ITEM/logs/arms_$TAG.done
