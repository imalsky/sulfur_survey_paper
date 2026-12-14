#!/bin/bash
# One ladder script over the five MIRI survey specs, in turn; each spec's JSON artifact is copied to its own name.
# usage: run_chain.sh <resolution_ladder|top_pressure_ladder>
set -u
cd /Users/imalsky/Documents/Emulators/VULCAN_Project/vulcan-retrieval
unset PYTHONSAFEPATH
export JAX_PLATFORMS=cpu
PY=/Users/imalsky/Documents/Emulators/VULCAN_Project/.venv/bin/python
D=scratch/survey_ladder
for s in wasp39b_all wasp17b_all wasp107b_all hd209458b_all hatp12b_all; do
  t0=$(date +%s)
  $PY validation/$1.py --spec scratch/survey_ladder/specs75/${s}_n75.yaml > $D/n75_$1_$s.log 2>&1
  rc=$?
  cp scratch/survey_ladder/specs75/output/validation/$1.json $D/n75_$1_$s.json 2>/dev/null
  echo "$s $1 exit $rc $(( $(date +%s) - t0 )) s" >> $D/n75_$1_done.txt
done
echo ALL_DONE >> $D/n75_$1_done.txt
