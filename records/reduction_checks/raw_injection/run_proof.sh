#!/bin/bash
# Proof of inject_uncal.py on 120 in-transit integrations of one WASP-166b G395M segment: cut, inject a flat 1 %
# and a flat 200 ppm change, run the driver's Stage 1 (Eureka!) on all three, compare. Writes DONE or FAILED.
set -Eeuo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
T=$P/scratch/raw_injection
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
SEG=jw02062003001_04102_00001-seg004_nrs1_uncal.fits
FIRST=600   # 0-based integration in segment 4; mid-transit is integration 661 of this file
COUNT=120   # at least 100, so the jump step takes the same sigma-clip path as a full segment
S3=$P/data/inhouse_reductions/WASP-166b/nrs1/Stage3/S3_2026-12-16_wasp166b_nrs1_run1/ap4_bg8/S3_wasp166b_nrs1_ap4_bg8_SpecData.h5
S4=$P/data/inhouse_reductions/WASP-166b/nrs1/Stage4_sci/S4_2026-12-16_wasp166b_nrs1_run1/ap4_bg8/S4_wasp166b_nrs1_ap4_bg8_LCData.h5
ORBIT=$P/data/inhouse_reductions/WASP-166b/orbit.json
PERIOD=5.44354215
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
LOG=$T/proof.log
trap 'date "+%F %T" > "$T/FAILED"' ERR
run() { taskset -c 36 "$PY" -E -s "$@" >> "$LOG" 2>&1; }
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
rm -f "$T/DONE" "$T/FAILED"
R=$T/runs
mkdir -p "$R/orig/uncal" "$R/inj1pct/uncal" "$R/inj200/uncal" "$T/tables" "$T/results"
[ -f "$R/orig/uncal/$SEG" ] || run "$HERE/cut_uncal.py" cut "$T/data/$SEG" "$R/orig/uncal/$SEG" $FIRST $COUNT
run "$HERE/cut_uncal.py" refs "$R/orig/uncal/$SEG"
SB=$(grep '^superbias ' "$LOG" | tail -1 | cut -d' ' -f2)
LIN=$(grep '^linearity ' "$LOG" | tail -1 | cut -d' ' -f2)
SAT=$(grep '^saturation ' "$LOG" | tail -1 | cut -d' ' -f2)
run "$HERE/make_tables.py" "$T/tables" G395 "$S4"
for v in 1pct 200; do
    tab=$T/tables/flat_${v}.csv; [ "$v" = 200 ] && tab=$T/tables/flat_200ppm.csv
    rm -f "$R/inj$v/uncal/"*
    run "$HERE/inject_uncal.py" "$R/orig/uncal/$SEG" "$R/inj$v/uncal/$SEG" --depth-table "$tab" \
        --ld-table "$T/tables/ld_quad.csv" --specdata "$S3" --orbit "$ORBIT" --detector nrs1 --period $PERIOD \
        --superbias "$SB" --linearity "$LIN" --saturation "$SAT" --seed 2062
done
say "injection done"
run "$HERE/proof.py" linearity "$R/orig/uncal/$SEG" "$SB" "$LIN" "$R/inj200/uncal/${SEG%.fits}_injected_columns.csv" \
    "$T/results/linearity.csv"
run "$HERE/proof.py" columns "$R/orig/uncal/$SEG" "$S3"
run "$HERE/proof.py" hdus "$R/orig/uncal/$SEG" "$R/inj1pct/uncal/$SEG"
for v in orig inj1pct inj200; do
    rm -rf "$R/$v/nrs1" "$R/$v/ecf"
    run "$HERE/proof.py" ecf "$P/code/reduction_pipeline/templates/S1.ecf" "$R/$v/ecf" "$R/$v" 766
    (cd "$R/$v" && taskset -c 36 "$PY" -E -s -c "from eureka.S1_detector_processing.s1_process import rampfitJWST; rampfitJWST('proof_nrs1', ecf_path='$R/$v/ecf/')" >> "$LOG" 2>&1)
    say "stage 1 $v done"
done
for v in 1pct 200; do
    tab=$T/tables/flat_${v}.csv; [ "$v" = 200 ] && tab=$T/tables/flat_200ppm.csv
    run "$HERE/proof.py" compare "$R/orig" "$R/inj$v" "$R/orig/uncal/$SEG" "$R/inj$v/uncal/${SEG%.fits}_injected_columns.csv" \
        "$ORBIT" $PERIOD "$T/tables/ld_quad.csv" "$tab" "$S3" "$T/results/compare_$v.csv"
done
date '+%F %T' > "$T/DONE"
