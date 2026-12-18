#!/bin/bash
# Stage 2, then Stage 3 with every file in one batch (nfiles 10), into s3nf/; otherwise as run_s23.sh.
# usage: run_s3nc.sh CPU RUN [RUN ...]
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
    [ -e "$run/S3NF_DONE" ] && continue
    s1=$(ls -d "$run"/out/S1_*/ | head -1)
    mkdir -p "$run/ecf2" "$run/ecf3nf"
    sed -e "s|^topdir .*|topdir   $run/|" -e "s|^inputdir .*|inputdir   ${s1#$run/}|" -e "s|^outputdir .*|outputdir   s2/|" \
        "$E/s2/S2_wasp166b_nrs1.ecf" > "$run/ecf2/S2_fb_nrs1.ecf"
    (cd "$run" && timeout 30m taskset -c "$cpu" "$PY" -E -s -c "from eureka.S2_calibrations import s2_calibrate; s2_calibrate.calibrateJWST('fb_nrs1', ecf_path='$run/ecf2/')" > "$run/s2nf.log" 2>&1) || { date > "$run/S3NF_FAILED"; continue; }
    s2=$(ls -d "$run"/s2/S2_*/ | head -1)
    sed -e "s|^topdir .*|topdir   $run/|" -e "s|^inputdir .*|inputdir   ${s2#$run/}|" -e "s|^outputdir .*|outputdir   s3nf/|" \
        -e "s|^ncpu .*|ncpu   1|" -e "s|^nfiles .*|nfiles   10|" "$E/s3/S3_wasp166b_nrs1.ecf" > "$run/ecf3nf/S3_fb_nrs1.ecf"
    grep -q "^nfiles   10" "$run/ecf3nf/S3_fb_nrs1.ecf" || { echo "nfiles not set" > "$run/S3NF_FAILED"; continue; }
    (cd "$run" && timeout 30m taskset -c "$cpu" "$PY" -E -s -c "from eureka.S3_data_reduction import s3_reduce; s3_reduce.reduce('fb_nrs1', ecf_path='$run/ecf3nf/')" > "$run/s3nf.log" 2>&1) || { date > "$run/S3NF_FAILED"; continue; }
    rm -rf "$run/s2"
    date > "$run/S3NF_DONE"
done
