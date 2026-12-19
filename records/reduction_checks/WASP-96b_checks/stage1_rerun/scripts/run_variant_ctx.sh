#!/bin/bash
# Run the frozen driver on one variant tree: NRS1 Stages FIRST..3, then Stage 4 on the published grid.
# usage: run_variant.sh NAME CPUS [FIRST]      (FIRST 1 or 2; default 1)
# Writes logs/NAME.log and the marker logs/NAME.done (or logs/NAME.failed).
set -uo pipefail
T=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1
NAME=$1; CPUS=$2; FIRST=${3:-1}
V=$T/v/$NAME
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
NT=$(taskset -c $CPUS python3 -c "import os; print(len(os.sched_getaffinity(0)))")
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=${CTX:-jwst_1535.pmap}
export OMP_NUM_THREADS=$NT MKL_NUM_THREADS=$NT OPENBLAS_NUM_THREADS=$NT NUMEXPR_NUM_THREADS=$NT MPLBACKEND=Agg
export TMPDIR=/home/imalsky/tmp
cd $V/code/reduction_pipeline
run() { echo "== $(date -Is) $*"; taskset -c $CPUS $PY reduce.py WASP-96b nrs1 "$@" || { echo "FAILED $*" > $T/logs/$NAME.failed; exit 1; }; }
for st in $(seq $FIRST 3); do run stage $st; done
run s4 pub
echo "== $(date -Is) done"
echo ok > $T/logs/$NAME.done
