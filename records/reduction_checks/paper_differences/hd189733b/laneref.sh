#!/bin/bash
# One lane of the F322W2 extraction-window test (process_ref322.py). Raw files read in place, never deleted.
O=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1
U=/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD189733b_F322W2/uncal
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
CPU=$1; shift
for s in "$@"; do
  free=$(quota -w | tail -1 | awk '{print int(($3-$2)/1048576)}')
  if [ "$free" -lt 25 ]; then echo "$(date +%T) stop: home free ${free} GB"; exit 1; fi
  f=$U/jw01633004001_04103_00001-seg${s}_nrcalong_uncal.fits
  [ -f $O/outref322/ref_seg${s}.npz ] || taskset -c $CPU /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $O/process_ref322.py $f $O/outref322 > $O/logs/ref_seg${s}.log 2>&1
  [ -f $O/outref322/ref_seg${s}.npz ] && echo "$(date +%T) seg$s ok" || echo "$(date +%T) seg$s FAILED"
done
touch $O/outref322/lane_$CPU.finished
