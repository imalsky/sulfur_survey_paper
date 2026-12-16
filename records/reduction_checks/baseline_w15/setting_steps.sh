#!/bin/bash
# Each setting where the survey's templates differ from the WASP-15b baseline, measured as one step away from it.
# Base: the published control files, with the three decided departures (cosmic rays at threshold 6, both Eureka!
# repairs, a 5 sigma binned clip). A step changes one setting to the template's value and runs on from that stage.
#   Stage 1: e10 expand_mask 10 (8) | bgy bg_y1 6, bg_y2 26 (16, 16) | s1p3 p3thresh 3 (NRS2 file: 5)
#   Stage 3: w13 window_len 13 (20) | bg0 bg_deg 0 (NRS2 file: -1) | s3p5 p3thresh 5 (NRS2 file: 3)
#   Stage 4: box25 box_width 25 (5 in the published products) | it5 maxiters 5 (10)
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
B=$P/scratch/baseline_w15
T=$B/steps
RD=$P/records/reduction_checks/baseline_w15
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
JUMP=jump_rejection_threshold=6.0
CLIP=sigma=5
mkdir -p "$T/logs"
say() { echo "$(date '+%F %T') $*" >> "$T/run.log"; }

stage() {  # tag det stage cpus settings...
    tag=$1; det=$2; st=$3; cpus=$4; shift 4
    arm=both; [ "$st" -le 2 ] && arm=shipped
    threads=4; [ "$st" = 1 ] && threads=1
    OMP_NUM_THREADS=$threads timeout 90m taskset -c "$cpus" "$PY" -E -s "$RD/run_setting_step.py" "$T/$tag" "$det" "$st" $arm R100 "$@" >> "$T/logs/${tag}_${det}_s$st.log" 2>&1
}
step() {  # tag det first_stage cpus settings of the first stage...
    tag=$1; det=$2; first=$3; cpus=$4; shift 4
    [ -e "$T/$tag/DONE_$det" ] && return 0
    mkdir -p "$T/$tag/$det"
    ln -sfn "$B/recut/clip6_A/$det/Stage4_shipped_R100" "$T/$tag/$det/Stage4_shipped_R100"  # limb darkening for lsq_depths.py
    if [ "$first" = 1 ]; then
        mkdir -p "$T/$tag/$det/uncal"; ln -sf "$B"/rung1/uncal/*_"${det}"_uncal.fits "$T/$tag/$det/uncal/"
    else
        ln -sfn "$B/recut/clip6_A/$det/Stage1" "$T/$tag/$det/Stage1"
    fi
    [ "$first" -ge 3 ] && [ "$tag" != base ] && ln -sfn "$T/base/$det/Stage2" "$T/$tag/$det/Stage2"
    [ "$first" -ge 4 ] && ln -sfn "$T/base/$det/Stage3_both" "$T/$tag/$det/Stage3_both"
    for st in 1 2 3 4; do
        [ "$st" -lt "$first" ] && continue
        [ "$tag" = base ] && [ "$st" = 1 ] && continue
        extra=(); [ "$st" = "$first" ] && extra=("$@")
        [ "$st" = 1 ] && extra+=("$JUMP")
        [ "$st" = 4 ] && extra+=("$CLIP")
        if [ "${#extra[@]}" -gt 0 ]; then stage "$tag" "$det" "$st" "$cpus" "${extra[@]}"; else
            arm=both; [ "$st" -le 2 ] && arm=shipped
            OMP_NUM_THREADS=4 timeout 90m taskset -c "$cpus" "$PY" -E -s "$RD/run_baseline.py" "$T/$tag" "$det" "$st" $arm R100 >> "$T/logs/${tag}_${det}_s$st.log" 2>&1
        fi || { say "FAILED $tag $det s$st"; return 1; }
    done
    [ "$first" = 1 ] && rm -rf "$T/$tag/$det/Stage2"
    date > "$T/$tag/DONE_$det"; say "$tag $det done"
}
( step base nrs1 2 12-19 && { step w13 nrs1 3 12-19 window_len=13; step box25 nrs1 4 12-19 box_width=25; step it5 nrs1 4 12-19 maxiters=5; step e10 nrs1 1 12-19 expand_mask=10; } ) &
( step base nrs2 2 20-27 && { step w13 nrs2 3 20-27 window_len=13; step bg0 nrs2 3 20-27 bg_deg=0; step s3p5 nrs2 3 20-27 p3thresh=5; step box25 nrs2 4 20-27 box_width=25; step it5 nrs2 4 20-27 maxiters=5; step e10 nrs2 1 20-27 expand_mask=10; } ) &
( step bgy nrs1 1 28-35 bg_y1=6 bg_y2=26; step s1p3 nrs2 1 28-35 p3thresh=3 ) &
( step bgy nrs2 1 36-43 bg_y1=6 bg_y2=26 ) &
wait
grep -q FAILED "$T/run.log" && date > "$T/FAILED" || date > "$T/DONE"
