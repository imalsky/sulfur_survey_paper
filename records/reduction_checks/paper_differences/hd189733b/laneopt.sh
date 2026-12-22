#!/bin/bash
# One lane of the optimal-weight background test. Args: CPU then FILTER:SEG pairs. F322W2 raw files are read in
# place (not ours, never deleted); F444W raw files are our download in uncal444 and are deleted after use.
O=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
CPU=$1; shift
for fs in "$@"; do
  F=${fs%%:*}; s=${fs##*:}
  free=$(quota -w | tail -1 | awk '{print int(($3-$2)/1048576)}')
  if [ "$free" -lt 25 ]; then echo "$(date +%T) stop: home free ${free} GB"; exit 1; fi
  if [ $F = F322W2 ]; then
    f=/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD189733b_F322W2/uncal/jw01633004001_04103_00001-seg${s}_nrcalong_uncal.fits; od=$O/outopt322
  else
    f=$O/uncal444/jw01633005001_04103_00001-seg${s}_nrcalong_uncal.fits; od=$O/outopt444
    until [ -f $f ] && ! systemctl --user -q is-active ov1dl444; do sleep 30; done
  fi
  [ -f $od/opt_seg${s}.npz ] || taskset -c $CPU /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $O/process_opt.py $F $f $od > $O/logs/opt${F}_seg${s}.log 2>&1
  if [ -f $od/opt_seg${s}.npz ]; then echo "$(date +%T) $F seg$s ok"; [ $F = F444W ] && rm -f $f; else echo "$(date +%T) $F seg$s FAILED"; fi
done
touch $O/laneopt_$CPU.finished
