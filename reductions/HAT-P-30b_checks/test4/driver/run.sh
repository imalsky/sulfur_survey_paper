#!/bin/bash
# usage: run.sh TARGET DETECTOR [stages...]   (runs on CPUs 24-55 only)
set -e
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu
export OMP_NUM_THREADS=32 MKL_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 NUMEXPR_NUM_THREADS=32
export MPLBACKEND=Agg
D=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/driver
T=$1; DET=$2; shift 2
if [ $# -gt 0 ]; then STAGES="--stages $*"; else STAGES=""; fi
taskset -c 24-55 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -I $D/reduce.py $T $DET $STAGES
echo RUN_DONE
