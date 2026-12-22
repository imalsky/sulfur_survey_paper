#!/bin/bash
# chain.sh DET CPUS "ENV:NAME:S1OPTS" ...   Stage 1 then Stage 2 (same env, default options) for each variant
set -uo pipefail
DET=$1; CPUS=$2; shift 2
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/wasp96b
for spec in "$@"; do
  IFS=: read -r ENV NAME OPTS <<< "$spec"
  free=$(df --output=avail -BG /home/imalsky | tail -1 | tr -dc 0-9)
  echo "== $NAME $DET env $ENV opts '$OPTS' (home free ${free}G) $(date)"
  bash $W/run_s1seg.sh $ENV $DET $NAME "$OPTS" $CPUS && bash $W/run_s2seg.sh $ENV $DET $NAME $NAME "" $CPUS || echo "FAILED $NAME $DET"
done
echo CHAIN_DONE
