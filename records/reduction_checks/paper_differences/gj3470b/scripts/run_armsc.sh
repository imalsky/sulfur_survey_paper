#!/bin/bash
# usage: run_arms.sh TAG   (waits for each cached segment, bounded)
TAG=$1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
ITEM=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3
cd $ITEM/scripts
for s in 1 2 3 4 5 6 7 8 9; do
  [ -f $ITEM/spectra/${TAG}_c/seg00$s.npz ] && continue
  n=0; while [ ! -f $ITEM/cache/$TAG/seg00$s.done ] && [ $n -lt 120 ]; do sleep 30; n=$((n+1)); done
  [ -f $ITEM/cache/$TAG/seg00$s.done ] || { echo "seg $s: cache missing" >> $ITEM/logs/armsc_$TAG.fail; continue; }
  taskset -c 48 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s arms3c.py $TAG $s 2>&1 | grep -v "Warning\|nanmedian\|nanmean\|np.roll\|R = np" || echo "seg $s failed" >> $ITEM/logs/armsc_$TAG.fail
done
echo done > $ITEM/logs/armsc_$TAG.done
