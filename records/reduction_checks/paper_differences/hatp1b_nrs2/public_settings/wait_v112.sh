#!/bin/bash
# Wait (up to 8 h) until home quota has at least 27 GB free, then run r8/run_112.sh with the given arguments.
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2
for i in $(seq 1 960); do
  free=$(quota -w -s | awk '$1=="/dev/sda1"{print $3-$2}')
  [ "$free" -ge 27 ] && { rm -rf $H/logs/r8_hp1_v112; exec /bin/bash $H/r8/run_112.sh "$@"; }
  sleep 30
done
mkdir -p $H/logs/r8_hp1_v112; echo "waited 8 h, home under 27 GB free" > $H/logs/r8_hp1_v112/failed
