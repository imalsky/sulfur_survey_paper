#!/bin/bash
# usage: run_cache.sh TAG CRDS_PATH CRDS_CONTEXT
TAG=$1
export CRDS_PATH=$2 CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=$3
export OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 NUMEXPR_NUM_THREADS=3 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
ITEM=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3
cd $ITEM/scripts
for s in 1 2 3 4 5 6 7 8 9; do
  [ -f $ITEM/cache/$TAG/seg00$s.done ] && continue
  free=$(quota -w | awk 'END{print int(($3-$2)/1048576)}')
  if [ "$free" -lt 25 ]; then echo "home free $free GB < 25: stop" >> $ITEM/logs/cache_$TAG.fail; break; fi
  taskset -c 46-49 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s stage1_cache.py $TAG $s || echo "seg $s failed" >> $ITEM/logs/cache_$TAG.fail
done
echo done > $ITEM/logs/cache_$TAG.done
