#!/bin/bash
# eu_chain.sh DET CPUS NCPU : Stage 2 if missing, then Stage 3 control and variants, one change each
set -uo pipefail
DET=$1; C=$2; N=$3
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/wasp96b
cd $W
if [ ! -f eu/$DET/Stage2_ctrl/DONE ]; then
  bash run_eu.sh $DET 2 ctrl $(ls -d eu/$DET/Stage1_ctrl/S1_* | sed "s#^eu/##")/ $C $N || exit 1
fi
S2=$(ls -d eu/$DET/Stage2_ctrl/S2_* | sed "s#^eu/##")/
for v in "ctrl" "p7t5:p7thresh=5" "p5t5:p5thresh=5" "p7t10:p7thresh=10"; do
  n=${v%%:*}; o=""; [ "$v" != "$n" ] && o=${v#*:}
  echo "== S3 $n $DET $o $(date)"
  bash run_eu.sh $DET 3 $n $S2 $C $N $o || echo "FAILED S3 $n $DET"
done
echo EU_CHAIN_DONE
