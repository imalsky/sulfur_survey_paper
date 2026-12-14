#!/bin/bash
set -e
export TMPDIR=/home/imalsky/tmp
C=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b_checks/test4/v10
timeout 7200 taskset -c 14 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -I \
  /home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b_checks/driver_original/query_mast.py 3838 5 $C/uncal_dl download
echo DOWNLOAD_DONE
