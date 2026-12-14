#!/bin/bash
# One ladder script over every survey spec, in turn; each spec's JSON artifact is copied to its own name.
# usage: run_chain.sh <resolution_ladder|top_pressure_ladder>
set -u
R=$HOME/VULCAN_Project/vulcan-retrieval; D=$R/scratch/survey_ladder_daw; cd $R
export JAX_PLATFORMS=cuda CUDA_VISIBLE_DEVICES=0 XLA_PYTHON_CLIENT_PREALLOCATE=false; unset PYTHONSAFEPATH
PY=$HOME/VULCAN_Project/.venv/bin/python
for f in runs/survey/*_all.yaml; do
  s=$(basename $f .yaml); t0=$(date +%s)
  $PY validation/$1.py --spec $f > $D/$1_$s.log 2>&1; rc=$?
  cp output/survey/validation/$1.json $D/$1_$s.json 2>/dev/null
  echo "$s $1 exit $rc $(( $(date +%s) - t0 )) s" >> $D/$1_done.txt
done
echo ALL_DONE >> $D/$1_done.txt
