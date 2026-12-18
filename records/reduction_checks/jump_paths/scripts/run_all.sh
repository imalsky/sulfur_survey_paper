#!/bin/bash
# Jump-method trace on the 120-integration WASP-166b G395M NRS1 stand-in (raw-injection cut, ints 5041-5160).
# Inputs: orig (as observed) and inj3000 (a 3000 ppm transit of ~60 integrations injected mid-file, fake orbit).
# Each input runs Stage 1 under the survey jump path (sigma clip across integrations, the default for >=100
# integrations) and the two-point path (minimum_sigclip_groups 100000), saving the jump output, then Stages 2-3
# with WASP-166b's saved control files. Second wave: jump skipped (orig, inj3000) and two-point at threshold 10 (orig). Four lanes, one CPU each (72-75). Writes ALL_DONE.
# Environment (all required; set before running):
#   JP_WORK      work folder: holds tables/ (flat_3000ppm.csv, orbit_fake60.json) and the inputs/, runs/, logs/ it writes
#   JP_PY        python of the Eureka! 1.4 environment
#   JP_RAW_ORIG  raw-injection run folder of the as-observed input (holds uncal/ and ecf/S1_proof_nrs1.ecf)
#   JP_LD_TABLE  quadratic limb-darkening table (ld_quad.csv) for the injection
#   CRDS_PATH    CRDS cache that holds references/jwst/nirspec
# TMPDIR comes from the caller's environment.
set -u
: "${JP_WORK:?set JP_WORK}" "${JP_PY:?set JP_PY}" "${JP_RAW_ORIG:?set JP_RAW_ORIG}" "${JP_LD_TABLE:?set JP_LD_TABLE}"
: "${CRDS_PATH:?set CRDS_PATH}"
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
P=$(cd "$HERE/../../../.." && pwd)  # repository root
W=$JP_WORK
PY=$JP_PY
SEG=jw02062003001_04102_00001-seg004_nrs1_uncal.fits
SRC=$JP_RAW_ORIG/uncal/$SEG
ORIG_ECF=$JP_RAW_ORIG/ecf/S1_proof_nrs1.ecf
E=$P/data/inhouse_reductions/WASP-166b/ecf/nrs1
S3REF=$P/data/inhouse_reductions/WASP-166b/nrs1/Stage3/S3_2026-12-16_wasp166b_nrs1_run1/ap4_bg8/S3_wasp166b_nrs1_ap4_bg8_SpecData.h5
C=$CRDS_PATH/references/jwst/nirspec
export CRDS_PATH CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
rm -f "$W/ALL_DONE"
mkdir -p "$W/inputs/orig" "$W/inputs/inj3000" "$W/logs"
ln -sf "$SRC" "$W/inputs/orig/$SEG"
if [ ! -f "$W/inputs/inj3000/$SEG" ]; then
    taskset -c 72 "$PY" -E -s "$P/records/reduction_checks/raw_injection/inject_uncal.py" "$SRC" "$W/inputs/inj3000/$SEG" \
        --depth-table "$W/tables/flat_3000ppm.csv" --ld-table "$JP_LD_TABLE" \
        --specdata "$S3REF" --orbit "$W/tables/orbit_fake60.json" --detector nrs1 --period 0.0859 \
        --superbias $C/jwst_nirspec_superbias_0343.fits --linearity $C/jwst_nirspec_linearity_0024.fits \
        --saturation $C/jwst_nirspec_saturation_0028.fits --seed 2062 > "$W/logs/inject.log" 2>&1 || { date > "$W/FAILED"; exit 1; }
fi

lane() {  # lane CPU INPUT MODE
    local cpu=$1 inp=$2 mode=$3 run=$W/runs/${2}_$3
    rm -rf "$run"; mkdir -p "$run/ecf" "$run/ecf2" "$run/ecf3"
    sed -e "s|^topdir .*|topdir   $W/|" -e "s|^inputdir .*|inputdir   inputs/$inp/|" \
        -e "s|^outputdir .*|outputdir   runs/${inp}_$mode/s1/|" "$ORIG_ECF" > "$run/ecf/S1_proof_nrs1.ecf"
    case $mode in tp|tp10) echo "minimum_sigclip_groups    100000" >> "$run/ecf/S1_proof_nrs1.ecf";; esac
    [ "$mode" = tp10 ] && sed -i -e "s|^jump_rejection_threshold .*|jump_rejection_threshold 10.0|" "$run/ecf/S1_proof_nrs1.ecf"
    [ "$mode" = nj ] && sed -i -e "s|^skip_jump .*|skip_jump     True|" "$run/ecf/S1_proof_nrs1.ecf"
    (cd "$run" && taskset -c "$cpu" "$PY" -E -s "$HERE/s1_savejump.py" "$run/ecf/") > "$run/s1.log" 2>&1 || { date > "$run/FAILED"; return; }
    local s1; s1=$(ls -d "$run"/s1/S1_*/ | head -1)
    sed -e "s|^topdir .*|topdir   $run/|" -e "s|^inputdir .*|inputdir   ${s1#$run/}|" -e "s|^outputdir .*|outputdir   s2/|" \
        "$E/s2/S2_wasp166b_nrs1.ecf" > "$run/ecf2/S2_jf_nrs1.ecf"
    (cd "$run" && taskset -c "$cpu" "$PY" -E -s -c "from eureka.S2_calibrations import s2_calibrate; s2_calibrate.calibrateJWST('jf_nrs1', ecf_path='$run/ecf2/')") > "$run/s2.log" 2>&1 || { date > "$run/FAILED"; return; }
    local s2; s2=$(ls -d "$run"/s2/S2_*/ | head -1)
    sed -e "s|^topdir .*|topdir   $run/|" -e "s|^inputdir .*|inputdir   ${s2#$run/}|" -e "s|^outputdir .*|outputdir   s3/|" \
        -e "s|^ncpu .*|ncpu   1|" "$E/s3/S3_wasp166b_nrs1.ecf" > "$run/ecf3/S3_jf_nrs1.ecf"
    (cd "$run" && taskset -c "$cpu" "$PY" -E -s -c "from eureka.S3_data_reduction import s3_reduce; s3_reduce.reduce('jf_nrs1', ecf_path='$run/ecf3/')") > "$run/s3.log" 2>&1 || { date > "$run/FAILED"; return; }
    rm -rf "$run/s2"
    date > "$run/DONE"
}
lane 72 orig sc & lane 73 orig tp & lane 74 inj3000 sc & lane 75 inj3000 tp &
wait
lane 72 orig nj & lane 73 orig tp10 & lane 74 inj3000 nj &
wait
date > "$W/ALL_DONE"
