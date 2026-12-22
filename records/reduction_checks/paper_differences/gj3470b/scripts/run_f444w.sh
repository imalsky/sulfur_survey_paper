#!/bin/bash
# F444W prediction test: download (query_mast.py), Stage 1 cache per segment (uncal deleted after), arms, fit.
I=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 NUMEXPR_NUM_THREADS=3 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
free=$(quota -w | awk 'END{print int(($3-$2)/1048576)}'); [ "$free" -lt 35 ] && { echo "free $free GB: stop" > $I/logs/f444w.fail; exit 1; }
if [ ! -f $I/logs/f444w_dl.done ]; then
  cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline
  taskset -c 46-49 $PY query_mast.py 1185 17 $I/f444w_uncal download nrcalong && echo ok > $I/logs/f444w_dl.done || { echo "download failed" >> $I/logs/f444w.fail; exit 1; }
fi
cd $I/scripts
for s in 1 2 3 4 5 6; do
  [ -f $I/cache/f444w/seg00$s.done ] && continue
  free=$(quota -w | awk 'END{print int(($3-$2)/1048576)}'); [ "$free" -lt 25 ] && { echo "free $free GB: stop" >> $I/logs/f444w.fail; exit 1; }
  taskset -c 46-49 $PY f444w_cache.py $s || { echo "cache seg $s failed" >> $I/logs/f444w.fail; exit 1; }
done
export OMP_NUM_THREADS=1
for s in 1 2 3 4 5 6; do
  [ -f $I/spectra/f444w/seg00$s.npz ] && continue
  taskset -c 49 $PY f444w_arms.py $s 2>&1 | grep -v "Warning\|nanmedian\|nanmean\|np.roll" || true
  [ -f $I/spectra/f444w/seg00$s.npz ] || { echo "arms seg $s failed" >> $I/logs/f444w.fail; exit 1; }
done
taskset -c 46-49 $PY f444w_fit.py 4 2>&1 | grep -v Warn
echo done > $I/logs/f444w.done
