#!/bin/bash
# Stage 2 + 3 variants of first pass A: each gives ONE of our first pass's own products to Stage 2, to locate which
# first-pass input moves our first pass towards the record's first_run spectra. Stage 1 is fpA's (linked), so a
# product that Stage 1 also reads (masks, timeseries, centroids in the group-level 1/f) is tested in Stage 2 only.
#
# usage: variants_driver.sh TWOPASS_DIR RECORD_REDUCTION_DIR
#
# Variants (work folder v_<name>, yaml variant_<name>.yaml = firstpass_A.yaml with one key set):
#   masks       outlier_maps    = fpA's three pixel-flag files            (CPU 37)
#   timeseries  soss_timeseries = fpA/products/white_lcurve_order1.npy     (CPU 38)
#   centroids   centroids       = fpA's TracingStep centroids csv         (CPU 37, after masks)
# Each runs run_pass.py part 2 (--first-pass) and part 3, logs to logs/v_<name>_part_<p>.log, deletes its Stage 2
# badpix files after Stage 3, and writes TWOPASS_DIR/markers/variants.DONE or variants.FAILED.
set -Eeuo pipefail
T=$1
R=$2
PY=/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache
export CRDS_SERVER_URL=https://jwst-crds.stsci.edu
export CRDS_CONTEXT=jwst_1293.pmap
export TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MPLBACKEND=Agg
mkdir -p "$T/markers"
rm -f "$T/markers/variants.DONE" "$T/markers/variants.FAILED"
trap 'echo "failed at line $LINENO" > "$T/markers/variants.FAILED"' ERR
PATHS=centroids,crds_cache_path,input_dir,outlier_maps,soss_background_file,soss_timeseries
S1=$T/fpA/pipeline_outputs_directory/Stage1
FLAGS="['$S1/jw01281003001_04101_00001-seg001_nis_pixelflags.fits', \
'$S1/jw01281003001_04101_00001-seg002_nis_pixelflags.fits', '$S1/jw01281003001_04101_00001-seg003_nis_pixelflags.fits']"
CA=$(ls "$T"/fpA/pipeline_outputs_directory/Stage2/*_centroids.csv)

make_yaml() {  # name key value
    local out=$T/variant_$1.yaml
    sed "s|^$2 : None\$|$2 : $3|" "$T/firstpass_A.yaml" > "$out"
    if [ "$(diff "$T/firstpass_A.yaml" "$out" | grep -c '^>')" != 1 ]; then
        echo "variant $1: expected exactly one changed line for key $2" >&2
        exit 1
    fi
}

run_variant() {  # name cpu
    local w=$T/v_$1 y=$T/variant_$1.yaml
    mkdir -p "$w/pipeline_outputs_directory"
    ln -sfn "$S1" "$w/pipeline_outputs_directory/Stage1"
    /usr/bin/time -v taskset -c "$2" "$PY" -E -s "$T/run_pass.py" "$y" 2 --work-dir "$w" --first-pass \
        --record-yaml "$R/run_DMS.yaml" --allow-changed "$PATHS" >> "$T/logs/v_$1_part_2.log" 2>&1
    local c3=()
    if [ "$1" != centroids ]; then
        c3=(--stage3-centroids "$(ls "$w"/pipeline_outputs_directory/Stage2/*_centroids.csv)")
    fi
    /usr/bin/time -v taskset -c "$2" "$PY" -E -s "$T/run_pass.py" "$y" 3 --work-dir "$w" "${c3[@]}" \
        >> "$T/logs/v_$1_part_3.log" 2>&1
    for f in "$w"/pipeline_outputs_directory/Stage2/*_badpixstep.fits; do
        echo "deleting $f ($(stat -c %s "$f") bytes) after its Stage 3" >> "$T/logs/deletions.log"
        rm -f "$f"
    done
}

make_yaml masks outlier_maps "$FLAGS"
make_yaml timeseries soss_timeseries "'$T/fpA/products/white_lcurve_order1.npy'"
make_yaml centroids centroids "'$CA'"
run_variant masks 37 &
p1=$!
run_variant timeseries 38 &
p2=$!
wait $p1
run_variant centroids 37
wait $p2
date -Is > "$T/markers/variants.DONE"
