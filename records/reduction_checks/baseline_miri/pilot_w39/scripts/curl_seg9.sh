#!/bin/bash
# Resume the download of segment 9 with curl (the astroquery download stalls on it); writes logs/seg9.done.
# usage: curl_seg9.sh
M=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/pilots/miri
F=jw02783001001_04103_00001-seg009_mirimage_uncal.fits
WANT=1475213760
URL="https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/$F"
for i in $(seq 1 60); do
  [ "$(stat -c %s $M/uncal/$F)" -eq $WANT ] && { date '+%F %T' > $M/logs/seg9.done; exit 0; }
  echo "$(date '+%F %T') attempt $i at $(stat -c %s $M/uncal/$F) bytes"
  taskset -c 34 curl -sS -L -C - --speed-limit 20000 --speed-time 60 -o $M/uncal/$F "$URL"
  sleep 5
done
date '+%F %T' > $M/logs/seg9.failed
