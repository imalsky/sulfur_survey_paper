#!/bin/bash
# usage: launch.sh <tag> <cpu> <ids> <jobs_json> <out_dir> <obs_npz> <work_dir> [extra fd_solve args]
# Starts one fd_solve group as a systemd user unit mfisher-<tag> (log logs/<tag>.log), from <work_dir>, which holds the
# run's case files and rundir/config.json.
set -eu
TAG=$1; CPU=$2; IDS=$3; JOBS=$4; OUT=$5; OBS=$6; WORK=$7; shift 7
M=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/mass_fisher
systemd-run --user --collect --unit=mfisher-$TAG --working-directory=$M -E TMPDIR=/home/imalsky/tmp \
  -p StandardOutput=append:$M/logs/$TAG.log -p StandardError=append:$M/logs/$TAG.log \
  /bin/bash $M/drive.sh $CPU $WORK $WORK/rundir/config.json $OBS $JOBS $IDS $OUT "$@"
