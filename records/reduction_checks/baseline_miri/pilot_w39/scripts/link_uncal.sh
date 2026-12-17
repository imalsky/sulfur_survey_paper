#!/bin/bash
# Link the nine uncal segments into runs/<variant>/seg<k>/uncal/ for each variant named.
# usage: link_uncal.sh VARIANT [VARIANT ...]
set -eu
M=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/pilots/miri
for v in "$@"; do
    for k in 1 2 3 4 5 6 7 8 9; do
        mkdir -p "$M/runs/$v/seg$k/uncal"
        ln -sf "$M/uncal/jw02783001001_04103_00001-seg00${k}_mirimage_uncal.fits" "$M/runs/$v/seg$k/uncal/"
    done
done
