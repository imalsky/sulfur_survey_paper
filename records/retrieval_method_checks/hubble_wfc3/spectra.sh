#!/bin/bash
# Run spectra.py on GPU 0 with the released engine: CPUS=<list> bash spectra.sh NAME [full N]
W=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/hubble_test
H=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks/exact
set -a
# shellcheck disable=SC1091
. /home/imalsky/VULCAN_Project/.env
set +a
export PYTHONPATH=$H/rel_vf/src:$H/rel_vj/src:/home/imalsky/VULCAN_Project/vulcan-retrieval/src:$H OMP_NUM_THREADS=4
export JAX_PLATFORMS=cuda CUDA_VISIBLE_DEVICES=0 XLA_PYTHON_CLIENT_PREALLOCATE=false JAX_COMPILATION_CACHE_DIR=$W/jcg
cd /home/imalsky/VULCAN_Project/vulcan-retrieval || exit 1
exec taskset -c "$CPUS" /home/imalsky/VULCAN_Project/.venv/bin/python -W ignore $W/spectra.py "$@"
