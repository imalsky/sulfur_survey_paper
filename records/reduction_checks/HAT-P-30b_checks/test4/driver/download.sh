#!/bin/bash
# usage: download.sh <program> <obs> <outdir>
set -e
mkdir -p "$3"
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu
/home/imalsky/VULCAN_Project/.eureka-env/bin/python -I /home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/driver/query_mast.py "$1" "$2" "$3" download
echo DOWNLOAD_DONE
