#!/bin/bash
# Stages 3, 4 and 5 of a plan, each stage as one pool of jobs on CPUs 28-34 (Stage 5: one channel per process).
# usage: downstream.sh PLANFILE
#   PLANFILE lines: "RUN S3ARM S4TAG FIT[,FIT...]" (RUN a folder name under runs/; S4TAG e.g. rec+oldwave).
#   Markers (from pool.sh): runs/RUN/s3_ARM, s4_TAG, s5_TAG_FIT .DONE or .FAILED; a stage whose marker is DONE
#   is skipped. Writes logs/downstream_<plan>.DONE at the end.
set -u
M=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/pilots/miri
SCRIPTS=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/pilot_w39/scripts
plan=$1
name=$(basename "$plan" .txt)
mapfile -t LINES < <(grep -v '^\s*#' "$plan" | grep -v '^\s*$')
j3=$M/jobs/${name}_s3.txt; j4=$M/jobs/${name}_s4.txt; j5=$M/jobs/${name}_s5.txt
: > "$j3"; : > "$j4"; : > "$j5"
declare -A seen
for line in "${LINES[@]}"; do
    read -r run arm tag fits <<< "$line"
    R=$M/runs/$run
    mkdir -p "$R/logs"
    if [ -z "${seen[$run/3/$arm]:-}" ] && [ ! -f "$R/s3_$arm.DONE" ]; then
        printf '%s\t%s\t%s\t3\t%s\n' "$R/s3_$arm" "$R/logs/s3_$arm.log" "$R" "$arm" >> "$j3"
    fi
    seen[$run/3/$arm]=1
    if [ -z "${seen[$run/4/$tag]:-}" ] && [ ! -f "$R/s4_$tag.DONE" ]; then
        printf '%s\t%s\t%s\t4\t%s\n' "$R/s4_$tag" "$R/logs/s4_$tag.log" "$R" "$tag" >> "$j4"
    fi
    seen[$run/4/$tag]=1
    for fit in ${fits//,/ }; do
        [ -f "$R/s5_${tag}_$fit.DONE" ] && continue
        mk=$R/s5_${tag}_$fit
        printf '%s\t%s\t%s\t5\t%s\n' "$mk" "$R/logs/s5_${tag}_${fit}_white.log" "$R" "$tag/$fit/white" >> "$j5"
        for k in $(seq 0 27); do
            printf '%s\t%s\t%s\t5\t%s\t%s\t28\n' "$mk" "$R/logs/s5_${tag}_${fit}_ch$k.log" "$R" "$tag/$fit" "$k" >> "$j5"
        done
    done
done
for j in "$j3" "$j4" "$j5"; do
    echo "$(date '+%F %T') $(basename "$j"): $(wc -l < "$j") jobs"
    [ -s "$j" ] && bash $SCRIPTS/pool.sh "$j"
    if ls $M/runs/*/*.FAILED > /dev/null 2>&1; then echo "failed markers:"; ls $M/runs/*/*.FAILED; fi
done
date '+%F %T' > "$M/logs/downstream_$name.DONE"
