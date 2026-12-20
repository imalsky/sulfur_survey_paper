#!/bin/bash
# Stage 4 reruns of HD 189733b F322W2 (s4run.py), recordDrift on: our bins (x positions) and Zhang's bins pinned
# to our columns through SPARTA's 2024 map (records/reduction_checks/nircam_wavelength/F322W2_Zhang_pinned.csv).
# usage: run_s4.sh WORK_DIR   (PY: the Eureka! Python; CRDS_PATH: the CRDS cache; TMPDIR set)
set -u
cd "$(dirname "$0")"
work=$1
: "${PY:?set PY to the Eureka! Python}" "${CRDS_PATH:?set CRDS_PATH to the CRDS cache}" "${TMPDIR:?set TMPDIR}"
export CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MPLBACKEND=Agg
mkdir -p "$work"
"$PY" -E -s s4run.py base bins/base.txt 2.4 3.95 "$work" > "$work/s4_base.log" 2>&1 || echo "FAIL base" >> "$work/s4_status" &
"$PY" -E -s s4run.py pinned bins/pinned_sparta2024.txt 2.4 3.96 "$work" > "$work/s4_pinned.log" 2>&1 || echo "FAIL pinned" >> "$work/s4_status" &
wait
echo finished > "$work/S4_ALL_DONE"
