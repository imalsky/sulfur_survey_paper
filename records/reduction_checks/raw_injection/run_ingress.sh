#!/bin/bash
# Time-dependence check: the same 120-integration cut, but with an orbit whose first contact falls mid-cut
# (tables/orbit_shifted.json), so f goes from exactly 1 to ingress values. Inject 1 %, Stage 1, compare.
set -Eeuo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
T=$P/scratch/raw_injection
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
SEG=jw02062003001_04102_00001-seg004_nrs1_uncal.fits
S3=$P/data/inhouse_reductions/WASP-166b/nrs1/Stage3/S3_2026-12-16_wasp166b_nrs1_run1/ap4_bg8/S3_wasp166b_nrs1_ap4_bg8_SpecData.h5
ORBIT=$T/tables/orbit_shifted.json
C=/scratch/imalsky/crds_cache/references/jwst/nirspec
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
LOG=$T/ingress.log
trap 'date "+%F %T" > "$T/INGRESS_FAILED"' ERR
run() { taskset -c 36 "$PY" -E -s "$@" >> "$LOG" 2>&1; }
R=$T/runs
V=$R/inj1pct_ingress
rm -rf "$V" "$T/INGRESS_DONE" "$T/INGRESS_FAILED"
mkdir -p "$V/uncal"
run "$HERE/inject_uncal.py" "$R/orig/uncal/$SEG" "$V/uncal/$SEG" --depth-table "$T/tables/flat_1pct.csv" \
    --ld-table "$T/tables/ld_quad.csv" --specdata "$S3" --orbit "$ORBIT" --detector nrs1 --period 5.44354215 \
    --superbias $C/jwst_nirspec_superbias_0343.fits --linearity $C/jwst_nirspec_linearity_0024.fits \
    --saturation $C/jwst_nirspec_saturation_0028.fits --seed 2062
run "$HERE/proof.py" ecf "$P/code/reduction_pipeline/templates/S1.ecf" "$V/ecf" "$V" 766
(cd "$V" && taskset -c 36 "$PY" -E -s -c "from eureka.S1_detector_processing.s1_process import rampfitJWST; rampfitJWST('proof_nrs1', ecf_path='$V/ecf/')" >> "$LOG" 2>&1)
run "$HERE/proof.py" compare "$R/orig" "$V" "$R/orig/uncal/$SEG" "$V/uncal/${SEG%.fits}_injected_columns.csv" \
    "$ORBIT" 5.44354215 "$T/tables/ld_quad.csv" "$T/tables/flat_1pct.csv" "$S3" "$T/results/compare_1pct_ingress.csv"
run "$HERE/proof.py" hdus "$R/orig/uncal/$SEG" "$V/uncal/$SEG"
date '+%F %T' > "$T/INGRESS_DONE"
