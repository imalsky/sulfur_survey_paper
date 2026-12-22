#!/bin/bash
# chain_multi.sh CPUS "DET:ENV:NAME:S1OPTS" ...  sequential Stage 1 + Stage 2 for each
set -uo pipefail
C=$1; shift
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/wasp96b
for spec in "$@"; do
  IFS=: read -r DET ENV NAME OPTS <<< "$spec"
  echo "== $NAME $DET env $ENV opts '$OPTS' $(date)"
  bash $W/run_s1seg.sh $ENV $DET $NAME "$OPTS" $C && bash $W/run_s2seg.sh $ENV $DET $NAME $NAME "" $C || echo "FAILED $NAME $DET"
done
echo CHAIN_DONE
