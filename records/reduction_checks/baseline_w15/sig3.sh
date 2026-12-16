#!/bin/bash
# WASP-15b with the 3 sigma binned clip: Stage 4 for both detectors, then Stage 5 for NRS2 and NRS1, on 8 CPUs.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
D=$P/scratch/baseline_w15/nrs2_diag
R=$P/scratch/baseline_w15/rung0
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
step() {
    local start=$SECONDS
    timeout 100m taskset -c 36-43 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s "$D/sig3.py" "$R" "$1" "$2" >> "$D/sig3_s$1_$2.log" 2>&1
    local rc=$?
    echo "$(date '+%F %T') s$1 $2 rc=$rc ($((SECONDS - start)) s)" >> "$D/sig3.log"
    [ $rc -eq 0 ] || { date '+%F %T' > "$D/SIG3_FAILED"; exit 1; }
}
step 4 nrs1; step 4 nrs2; date '+%F %T' > "$D/SIG3_S4_DONE"
step 5 nrs2; step 5 nrs1; date '+%F %T' > "$D/SIG3_DONE"
