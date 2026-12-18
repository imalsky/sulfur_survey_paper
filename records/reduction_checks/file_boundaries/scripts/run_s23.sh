#!/bin/bash
# Stages 2 and 3 (WASP-166b's saved control files, nfiles 1) on the Stage 1 output of one run folder.
# usage: run_s23.sh CPU RUN [RUN ...]   (RUN is a runs/s1_<cut>_<config> folder name)
set -u
B=${WORK:?set WORK to the work folder; runs/ go inside it}
E=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)/data/inhouse_reductions/WASP-166b/ecf/nrs1
PY=${PY:?set PY to the Eureka! Python}
: "${CRDS_PATH:?set CRDS_PATH to the CRDS cache}"
export CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
: "${TMPDIR:?set TMPDIR}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
cpu=$1; shift
for name in "$@"; do
    run=$B/runs/$name
    [ -e "$run/S3_DONE" ] && continue
    s1=$(ls -d "$run"/out/S1_*/ | head -1)
    mkdir -p "$run/ecf2" "$run/ecf3"
    sed -e "s|^topdir .*|topdir   $run/|" -e "s|^inputdir .*|inputdir   ${s1#$run/}|" -e "s|^outputdir .*|outputdir   s2/|" \
        "$E/s2/S2_wasp166b_nrs1.ecf" > "$run/ecf2/S2_fb_nrs1.ecf"
    (cd "$run" && timeout 30m taskset -c "$cpu" "$PY" -E -s -c "from eureka.S2_calibrations import s2_calibrate; s2_calibrate.calibrateJWST('fb_nrs1', ecf_path='$run/ecf2/')" > "$run/s2.log" 2>&1) || { date > "$run/S23_FAILED"; continue; }
    s2=$(ls -d "$run"/s2/S2_*/ | head -1)
    sed -e "s|^topdir .*|topdir   $run/|" -e "s|^inputdir .*|inputdir   ${s2#$run/}|" -e "s|^outputdir .*|outputdir   s3/|" \
        -e "s|^ncpu .*|ncpu   1|" "$E/s3/S3_wasp166b_nrs1.ecf" > "$run/ecf3/S3_fb_nrs1.ecf"
    (cd "$run" && timeout 30m taskset -c "$cpu" "$PY" -E -s -c "from eureka.S3_data_reduction import s3_reduce; s3_reduce.reduce('fb_nrs1', ecf_path='$run/ecf3/')" > "$run/s3.log" 2>&1) || { date > "$run/S23_FAILED"; continue; }
    rm -rf "$run/s2"
    date > "$run/S3_DONE"
done
