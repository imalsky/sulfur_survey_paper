#!/bin/bash
# Download the 11 F444W uncal segments of HD 189733b (1633/5), at most WIN files on disk at once.
# The processor deletes a file after use and touches <file>.done.
D=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1/uncal
WIN=${WIN:-4}
for s in 001 002 003 004 005 006 007 008 009 010 011; do
  f=jw01633005001_04103_00001-seg${s}_nrcalong_uncal.fits
  while true; do
    n=$(ls $D/*.fits $D/*.part 2>/dev/null | wc -l)
    [ "$n" -lt "$WIN" ] && break
    sleep 20
  done
  (
    for try in 1 2 3 4; do
      curl -s -f -L -o $D/$f.part "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/$f" && \
      [ "$(stat -c %s $D/$f.part)" -ge 750934080 ] && mv $D/$f.part $D/$f && echo "$(date +%T) got $f" && exit 0
      echo "$(date +%T) retry $try $f"; rm -f $D/$f.part; sleep 30
    done
    echo "$(date +%T) FAILED $f"
  ) &
  sleep 5
done
wait
echo "$(date +%T) download finished"
touch $D/ALL_DOWNLOADED
