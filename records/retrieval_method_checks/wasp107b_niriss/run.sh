#!/bin/bash
# WASP-107b with and without its NIRISS spectrum: light curves refitted, free-gas fits, and the saved rows without NIRISS.
# Run from this folder. It reads the folder vulcan-retrieval/scratch/survey_checks, which holds the scripts of
# reweighting/scripts and second_retrieval, the final spectra and the finished runs' binned rows.
set -e
ROOT=$(dirname "$(git rev-parse --show-toplevel)")
CHECKS=$ROOT/vulcan-retrieval/scratch/survey_checks
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 JAX_PLATFORMS=cpu
CPUS=${CPUS:-8-67}
eureka() { taskset -c "$CPUS" "$ROOT/.eureka-env/bin/python" -s -W ignore "$@"; }
rows() { PYTHONPATH=$CHECKS taskset -c "$CPUS" "$ROOT/.venv/bin/python" -W ignore "$@"; }
free() { PYTHONPATH=$CHECKS/second:$CHECKS/second/site taskset -c "$CPUS" "$ROOT/.prt-env/bin/python" -W ignore fit.py "$@"; }

eureka refit.py | tee refit.log
eureka ld_by_star.py | tee ld_by_star.log
rows refit_eval.py | tee refit_eval.log
rows without_niriss.py | tee without_niriss.log
[ "$1" = quick ] && exit 0
rows spectra.py
{
  free soss_ours none 26 13
  for d in soss_ldfree soss_krish all 'all:!NIRISS'; do free "$d" none 4 4; done
  for d in soss_ours all; do free "$d" star 5 5; done
  for d in soss_free2 soss_fix2; do free "$d" none 2 2; free "$d" star 3 3; done
} | grep -v -i 'load\|^$' | tee free_fits.log
