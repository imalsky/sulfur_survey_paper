#!/bin/bash
# HD 209458b F322W2 prediction test (findings test 16): production Stage 1-2 (13 segments), then unbatched Stage 3
# arms and Stage 4 pub grid, then paired depths against Maguire et al. 2026's F322W2 Eureka! light curves.
# usage: run_f322.sh LABEL:KEY=VAL,KEY=VAL[:w] ...
set -uo pipefail
I=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item2
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
C=$I/cal322_prod
cd $I/scripts
NT=2 source $I/scripts/env.sh
export NPART=4 S1SET=""
if [ ! -f $I/logs/S12_322_DONE ]; then
  echo "$(date +%T) S12 F322W2 start"
  pids=()
  for grp in "001 008" "002 009" "003 010" "004 011" "005 012" "006 013" "007"; do
    $PY s12_split322.py prod322 0 2 $C $grp >> $I/logs/s12_322.log 2>&1 &
    pids+=($!)
  done
  for p in "${pids[@]}"; do wait $p || { echo "S12 failed"; exit 1; }; done
  n=$(ls $C/*calints.fits | wc -l); [ "$n" = 52 ] || { echo "calints $n, not 52"; exit 1; }
  touch $I/logs/S12_322_DONE
fi
echo "$(date +%T) S12 F322W2 done"
NT=12 source $I/scripts/env.sh
for spec in "$@"; do
  label=${spec%%:*}; rest=${spec#*:}; kv=${rest%%:*}; w=""; [ "$rest" != "$kv" ] && w=${rest##*:}
  [ -f $I/logs/S3_322_$label.done ] && continue
  script=s3_run322.py; [ "$w" = w ] && script=s3_run_w322.py
  $PY $script $label $C 12 nfiles=1000 ${kv//,/ } > $I/logs/s3_322_$label.log 2>&1; rc=$?
  echo "$(date +%T) s3 $label exit $rc"; [ $rc = 0 ] || continue
  touch $I/logs/S3_322_$label.done
  r=$(ls -d $I/s3_322/$label/Stage3/S3_* | head -1)
  bash $I/scripts/s4_322.sh $label $r > $I/logs/s4_322_$label.log 2>&1; echo "$(date +%T) s4 $label exit $?"
done
echo "$(date +%T) run_f322 done"
touch $I/logs/F322_DONE
