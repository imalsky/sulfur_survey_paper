#!/bin/bash
# usage: run_chain.sh <unit tag> <spec stem>...   one ladder per spec, in turn; marker lines go to done_<tag>.txt
set -u
R=/home/imalsky/VULCAN_Project/vulcan-retrieval; D=$R/scratch/top_down; cd $R
export JAX_PLATFORMS=cuda CUDA_VISIBLE_DEVICES=0 XLA_PYTHON_CLIENT_PREALLOCATE=false OMP_NUM_THREADS=4 TMPDIR=/home/imalsky/tmp
unset PYTHONSAFEPATH
PY=/home/imalsky/VULCAN_Project/.venv/bin/python
tag=$1; shift
for s in "$@"; do
  t0=$(date +%s)
  $PY $D/top_down_ladder.py --spec runs/survey/$s.yaml --out $D/$s.json > $D/$s.log 2>&1; rc=$?
  echo "$s exit $rc $(( $(date +%s) - t0 )) s" >> $D/done_$tag.txt
done
echo ALL_DONE >> $D/done_$tag.txt
