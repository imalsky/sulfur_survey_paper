#!/bin/bash
# Hybrid test: rung 1's Stage 1 for the first two files, and the third file (integrations 460-684) with the
# jump step skipped. It shows whether missing cosmic-ray flags raise the level after the transit.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
T=$P/scratch/baseline_w15/rung1_nojump3
RB=$P/records/reduction_checks/baseline_w15/run_baseline.py
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
say() { echo "$(date '+%F %T') $*" >> "$T/run.log"; }
fail() { say "FAILED at $1"; date > "$T/FAILED"; exit 1; }
OMP_NUM_THREADS=1 timeout 60m taskset -c 12-19 "$PY" -E -s -c "from eureka.S1_detector_processing import s1_process; s1_process.rampfitJWST('nirspec_WASP-15_nrs2', ecf_path='$T/ecf/')" >> "$T/logs/s1.log" 2>&1 || fail s1
say "s1 seg003 without the jump step: done"
f=$(ls "$T"/nrs2/Stage1_seg3/S1_*/jw*seg003_nrs2_rateints.fits) || fail find
ln -sf "$f" "$T/nrs2/Stage1/"
for st in 2 3 4; do
    OMP_NUM_THREADS=4 timeout 60m taskset -c 12-19 "$PY" -E -s "$RB" "$T" nrs2 $st shipped R100 >> "$T/logs/s$st.log" 2>&1 || fail s$st
    say "s$st done"
done
date > "$T/DONE"
