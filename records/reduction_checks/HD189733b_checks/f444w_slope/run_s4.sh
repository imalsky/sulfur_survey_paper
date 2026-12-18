#!/bin/bash
# Stage 4 reruns of HD 189733b F444W on the four bin files of bins/ (s4run.py), one after another.
# usage: run_s4.sh WORK_DIR   (PY: the Eureka! Python; CRDS_PATH: the CRDS cache; TMPDIR set)
set -u
cd "$(dirname "$0")"
work=$1
: "${PY:?set PY to the Eureka! Python}" "${CRDS_PATH:?set CRDS_PATH to the CRDS cache}" "${TMPDIR:?set TMPDIR}"
export CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MPLBACKEND=Agg
mkdir -p "$work"
for b in base sparta2024 sparta2023 plus3nm; do
  d=0; [ "$b" = base ] && d=1
  "$PY" -E -s s4run.py "$b" "bins/$b.txt" "$d" "$work" > "$work/s4_$b.log" 2>&1 || echo "FAIL $b" >> "$work/s4_status"
done
echo finished > "$work/S4_ALL_DONE"
