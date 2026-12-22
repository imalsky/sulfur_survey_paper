#!/bin/bash
# Item 2 (c): production-setting Stages 1-2 (all 10 segments), then Stage 3 variants toward the second Eureka!
# reduction's stated settings (Maguire et al. 2026 Sec. 2.1.1), Stage 4 pub grid of each.
set -uo pipefail
I=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item2
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
cd $I/scripts
NT=3 source $I/scripts/env.sh
C=$I/cal_prod
echo "$(date +%T) start S12 prod"
if [ ! -f $I/logs/S12_PROD_DONE ]; then
  $PY s12_split.py prod 0 ${S1CORES:-1} $C 001 002 003 004 005 006 007 008 009 010 || { echo "S12 failed"; touch $I/logs/C1_FAILED; exit 1; }
  touch $I/logs/S12_PROD_DONE
fi
echo "$(date +%T) S12 done"
run() { l=$1; shift; [ -f $I/logs/S3_$l.done ] && return; $PY s3_run.py $l $C 3 nfiles=${S3NFILES:-8} "$@" > $I/logs/s3_$l.log 2>&1; rc=$?; echo "$(date +%T) s3 $l exit $rc"; [ $rc = 0 ] && touch $I/logs/S3_$l.done; }
run ctrl
run bg8 bg_hw=8
run ap3 spec_hw=3
run deg0 bg_deg=0 bg_method=mean
run mag bg_hw=8 spec_hw=3 bg_deg=0 bg_method=mean
for l in ctrl bg8 ap3 deg0 mag; do
  r=$(ls -d $I/s3/$l/Stage3/S3_* 2>/dev/null | head -1)
  [ -n "$r" ] && bash $I/scripts/s4.sh $l $r > $I/logs/s4_$l.log 2>&1; echo "$(date +%T) s4 $l exit $?"
done
echo "$(date +%T) C1_DONE"; touch $I/logs/C1_DONE
