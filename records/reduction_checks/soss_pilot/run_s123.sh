#!/bin/bash
# usage: run_s123.sh VISIT   Stages 1, 2, 3 in turn, each under a 100-minute limit, with disk use logged.
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/soss_pilot
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
v=$1
for s in 1 2 3; do
    echo "DISK before stage $s: $(du -sm /scratch/imalsky/soss_pilot | cut -f1) MB; $(quota -s 2>/dev/null | awk '/nvme0n1p1/{print $2" used of "$4}')"
    timeout 100m "$PY" -E -s $P/pilot.py $v stage $s || { echo "STAGE $s FAILED"; exit 1; }
done
echo "DISK after stage 3: $(du -sm /scratch/imalsky/soss_pilot | cut -f1) MB"
