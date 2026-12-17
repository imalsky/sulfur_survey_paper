#!/bin/bash
# Stage 1+2 of every Stage 1 variant on each uncal segment as soon as its download is complete (size = MAST size).
# usage: s12_watch.sh VARIANT [VARIANT ...]   One pool of (variants) jobs per segment on CPUs 28-33; markers
# runs/<variant>/seg<k>_s12.DONE|FAILED (from pool.sh); writes logs/s12_watch.DONE when all segments are handled.
set -u
M=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/pilots/miri
SCRIPTS=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/pilot_w39/scripts
SIZE_A=1482701760   # MAST size of segments 1-6
SIZE_B=1475213760   # MAST size of segments 7-9
WAIT_LIMIT_S=14400  # give up after 4 hours without a new segment
bash $SCRIPTS/link_uncal.sh "$@"
rm -f $M/logs/s12_watch.DONE
done_segs=" "
waited=0
while [ "$(echo $done_segs | wc -w)" -lt 9 ]; do
    started=0
    for k in 1 2 3 4 5 6 7 8 9; do
        case "$done_segs" in *" $k "*) continue ;; esac
        f=$M/uncal/jw02783001001_04103_00001-seg00${k}_mirimage_uncal.fits
        want=$SIZE_A; [ $k -ge 7 ] && want=$SIZE_B
        [ -f "$f" ] && [ "$(stat -c %s "$f")" -eq $want ] || continue
        jf=$M/jobs/s12_seg$k.txt
        : > "$jf"
        for v in "$@"; do
            [ -f "$M/runs/$v/seg${k}_s12.DONE" ] && continue
            [ "$v" = rec ] && [ $k -eq 2 ] && [ -f "$M/runs/rec/seg2_first.DONE" ] && continue
            printf '%s\t%s\t%s\t12\t%s\t%s\n' "$M/runs/$v/seg${k}_s12" "$M/runs/$v/logs/s12_seg$k.log" "$M/runs/$v" "$v" "$k" >> "$jf"
        done
        echo "$(date '+%F %T') segment $k complete: $(wc -l < "$jf") jobs"
        [ -s "$jf" ] && bash $SCRIPTS/pool.sh "$jf" 28 29 30 31 32 33
        done_segs="$done_segs$k "
        started=1
        waited=0
    done
    if [ $started -eq 0 ]; then
        sleep 60; waited=$((waited + 60))
        [ $waited -gt $WAIT_LIMIT_S ] && { echo "no new segment for $WAIT_LIMIT_S s"; exit 1; }
    fi
done
date '+%F %T' > $M/logs/s12_watch.DONE
