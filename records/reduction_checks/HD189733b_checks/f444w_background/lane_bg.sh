#!/bin/bash
# One lane: process the listed segments in order on one CPU; delete each uncal file after its npz exists.
I=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1
CPU=$1; shift
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
for s in "$@"; do
  f=$I/uncal/jw01633005001_04103_00001-seg${s}_nrcalong_uncal.fits
  while [ ! -f $f ]; do sleep 20; done
  if [ ! -f $I/outbg/seg${s}.npz ]; then
    taskset -c $CPU /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $I/process_bg.py $f $I/outbg --trace $I/out/trace.npy > $I/logs/bg_seg${s}.log 2>&1
  fi
  if [ -f $I/outbg/seg${s}.npz ]; then rm -f $f; echo "$(date +%T) seg$s ok"; else echo "$(date +%T) seg$s FAILED"; fi
done
touch $I/outbg/lane_$CPU.finished
