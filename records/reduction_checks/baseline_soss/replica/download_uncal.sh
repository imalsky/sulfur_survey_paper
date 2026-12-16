#!/bin/bash
# Run download_uncal.py on CPU 35 up to five times (one try and four retries); partial files resume on each run.
# usage: download_uncal.sh      (launched as a user unit)
set -u
HERE=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_soss/replica
export TMPDIR=/home/imalsky/tmp
for attempt in 1 2 3 4 5; do
    echo "download run $attempt start $(date -Is)"
    if taskset -c 35 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s "$HERE/download_uncal.py" \
        /scratch/imalsky/soss_replica/DMS_uncal; then
        echo "download run $attempt verified $(date -Is)"
        exit 0
    fi
    echo "download run $attempt failed with $? at $(date -Is)"
    sleep 30
done
exit 1
