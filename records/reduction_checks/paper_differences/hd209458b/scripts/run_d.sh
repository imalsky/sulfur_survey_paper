#!/bin/bash
# Review point D, HD 209458b F444W against Maguire et al. 2026, unbatched Stage 3 (one batch of every file, as
# production ran: its Stage 3 log shows "batch 1 of 1").
# usage: run_d.sh VARIANT S1SET LABEL:KEY=VAL,KEY=VAL[:w] ...
#   VARIANT  Stage 1-2 set name (cal_<VARIANT>), S1SET the Stage 1 change ("" for production)
#   each LABEL gets a Stage 3 from s3_run.py (or s3_run_w.py, weighted-average background, with the :w suffix),
#   then Stage 4 pub grid (s4.sh). Paired comparisons afterwards with paired_c.py.
set -uo pipefail
I=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item2
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
VARIANT=$1; export S1SET=$2; shift 2
C=$I/cal_$VARIANT
cd $I/scripts
NT=2 source $I/scripts/env.sh
export NPART=4
if [ ! -f $I/logs/S12_${VARIANT}_DONE ]; then
  echo "$(date +%T) S12 $VARIANT start (S1SET='$S1SET')"
  pids=()
  for pair in "001 006" "002 007" "003 008" "004 009" "005 010"; do
    $PY s12_split.py $VARIANT 0 2 $C $pair >> $I/logs/s12_${VARIANT}.log 2>&1 &
    pids+=($!)
  done
  for p in "${pids[@]}"; do wait $p || { echo "S12 failed"; exit 1; }; done
  n=$(ls $C/*calints.fits | wc -l); [ "$n" = 40 ] || { echo "calints $n, not 40"; exit 1; }
  touch $I/logs/S12_${VARIANT}_DONE
fi
echo "$(date +%T) S12 $VARIANT done"
NT=12 source $I/scripts/env.sh
for spec in "$@"; do
  label=${spec%%:*}; rest=${spec#*:}; kv=${rest%%:*}; w=""; [ "$rest" != "$kv" ] && w=${rest##*:}
  [ -f $I/logs/S3_$label.done ] && continue
  script=s3_run.py; [ "$w" = w ] && script=s3_run_w.py
  $PY $script $label $C 12 nfiles=1000 ${kv//,/ } > $I/logs/s3_$label.log 2>&1; rc=$?
  echo "$(date +%T) s3 $label exit $rc"; [ $rc = 0 ] || continue
  touch $I/logs/S3_$label.done
  r=$(ls -d $I/s3/$label/Stage3/S3_* | head -1)
  bash $I/scripts/s4.sh $label $r > $I/logs/s4_$label.log 2>&1; echo "$(date +%T) s4 $label exit $?"
done
echo "$(date +%T) run_d $VARIANT done"
touch $I/logs/D_${VARIANT}_DONE
