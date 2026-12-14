#!/bin/bash
# Re-download the HAT-P-30b uncal files (program 3838, obs 5) for the version-matched rerun. Untrusted data: read only by jwst/astropy.
set -e
export TMPDIR=/home/imalsky/tmp
C=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b_checks/test4
timeout 7200 taskset -c 14 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -I \
  /home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/driver/query_mast.py 3838 5 $C/uncal_dl download
echo DOWNLOAD_DONE
