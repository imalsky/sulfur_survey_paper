#!/bin/bash
# Stops this task's units if home quota free space falls below 40 GB; checks every 2 min, ends after 4 h or on STOP_WATCH.
F=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/flat_offsets
for i in $(seq 1 120); do
  u=$(quota -s 2>/dev/null | awk '/sda1/{print $2}' | tr -d 'G'); free=$((500 - u))
  echo "$(date +%T) free ${free}G"
  if [ "$free" -lt 40 ]; then
    echo "BELOW 40G: stopping units"; systemctl --user stop fo-soss-s1 fo-w107 fo-soss-s2 2>/dev/null; touch $F/QUOTA_STOPPED; exit 0
  fi
  [ -e $F/STOP_WATCH ] && exit 0
  sleep 120
done
