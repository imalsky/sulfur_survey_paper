#!/bin/bash
# One systemd unit: emcee refits of the named variants on CPUs 34-41; writes mcmc_<variant>.csv and a done marker.
set -euo pipefail
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/miri_pass_bar_traces/wasp107b
tag=$1; shift
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
rm -f "done_$tag"
timeout 5300 taskset -c 34-41 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s mcmc.py 8 "$@"
date > "done_$tag"
