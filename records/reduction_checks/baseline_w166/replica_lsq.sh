#!/bin/bash
# WASP-166b replicas of Mayo et al. 2025: Stage 5 by least squares (run_mayo.py ... lsq), on the light curves the
# stopped nested-sampling runs left, then the arm with both Eureka! repairs. Two replicas: the published Stage 2-5
# files on our own Stage 2 output (ourS1), and on today's archive rate files (mast).
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
T=$P/scratch/baseline_w166
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

replica() {  # folder cpus
    R=$T/$1; cpus=$2
    step() {  # stage arm [lsq]
        t0=$SECONDS
        if timeout 90m taskset -c "$cpus" "$PY" -E -s "$P/records/reduction_checks/baseline_w166/run_mayo.py" "$R" "$@" >> "$R/logs/s$1_$2${3:+_$3}.log" 2>&1; then
            echo "$(date '+%F %T') s$1_$2${3:+_$3} rc=0 ($(( SECONDS - t0 )) s)" >> "$R/run.log"
        else
            echo "$(date '+%F %T') s$1_$2${3:+_$3} FAILED" >> "$R/run.log"; date > "$R/FAILED_LSQ"; return 1
        fi
    }
    step 5 shipped lsq && step 3 both && step 4 both && step 5 both lsq && date > "$R/DONE_LSQ"
}
replica ourS1 56-59 &
replica mast 8-11 &
wait
