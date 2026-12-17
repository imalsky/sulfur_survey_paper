#!/bin/bash
# As stage.sh, for an arm named ctx<NNNN>: the record arm under CRDS context jwst_<NNNN>.pmap
# Writes runs/ARM/.done_S<N> after each stage (with its wall time in s and peak disk of runs/ARM in MB),
# and runs/ARM/.failed_S<N> on a failure, then stops.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/pilots/nircam
SCRIPTS=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_nircam/pilot_f322w2/scripts
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
CPUS=$1; ARM=$2; CTX=${ARM#ctx}; shift 2
N=$(taskset -c "$CPUS" nproc)
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_${CTX}.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p "$P/runs/$ARM"
for S in "$@"; do
  rm -f "$P/runs/$ARM/.done_S$S" "$P/runs/$ARM/.failed_S$S"
  echo "=== $(date -Is) arm $ARM stage $S on CPUs $CPUS ($N)"
  t0=$(date +%s); peak=0
  ( while sleep 20; do du -sm "$P/runs/$ARM" | cut -f1 >> "$P/runs/$ARM/.du_S$S"; done ) &
  DUPID=$!
  cd "$P/runs/$ARM"
  taskset -c "$CPUS" "$PY" -E -s "$SCRIPTS/run_ctx.py" "$P" "$ARM" "$S"
  rc=$?
  kill "$DUPID" 2>/dev/null; wait "$DUPID" 2>/dev/null
  peak=$(sort -n "$P/runs/$ARM/.du_S$S" 2>/dev/null | tail -1)
  t1=$(date +%s)
  if [ $rc -ne 0 ]; then
    echo "rc=$rc wall_s=$((t1 - t0))" > "$P/runs/$ARM/.failed_S$S"; exit $rc
  fi
  echo "wall_s=$((t1 - t0)) peak_mb=${peak:-0}" > "$P/runs/$ARM/.done_S$S"
  echo "=== $(date -Is) arm $ARM stage $S done in $((t1 - t0)) s, peak ${peak:-0} MB"
done
