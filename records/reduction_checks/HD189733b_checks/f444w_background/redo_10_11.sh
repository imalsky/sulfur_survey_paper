#!/bin/bash
# Segments 10 and 11 of the background decomposition, one raw file on disk at a time.
I=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
for s in 010 011; do
  f=$I/uncal/jw01633005001_04103_00001-seg${s}_nrcalong_uncal.fits
  for try in 1 2 3 4; do
    curl -s -f -L -o $f.part "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/$(basename $f)" && \
      [ "$(stat -c %s $f.part)" -ge 750934080 ] && mv $f.part $f && break
    rm -f $f.part; sleep 30
  done
  [ -f $f ] || { echo "$(date +%T) download FAILED $s"; exit 1; }
  echo "$(date +%T) got $s"
  taskset -c 66 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $I/process_bg.py $f $I/outbg --trace $I/out/trace.npy > $I/logs/bg_seg${s}.log 2>&1
  rm -f $f
  [ -f $I/outbg/seg${s}.npz ] && echo "$(date +%T) seg$s ok" || { echo "$(date +%T) seg$s FAILED"; exit 1; }
done
touch $I/outbg/redo_10_11.finished
