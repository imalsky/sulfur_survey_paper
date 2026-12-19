#!/bin/bash
# One systemd unit: mcmc13.py on one variant's Stage 4 pub light curves.
# usage: run_mcmc13.sh NAME LCDATA_H5 CPULIST NPROC [MODEL]
set -euo pipefail
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/miri_pass_bar_traces/wasp107b/stage13
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
rm -f "done_$1"
timeout 5300 taskset -c "$3" /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s mcmc13.py "$4" "$1" "$2" "${5:-control}"
