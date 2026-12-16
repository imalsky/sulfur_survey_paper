#!/bin/bash
# WASP-15b NRS2 without the unbinned Stage 4 clip: Stages 4 and 5 on 8 CPUs.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
D=$P/scratch/baseline_w15/nrs2_diag
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
if timeout 100m taskset -c 28-35 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s "$D/noclip.py" "$P/scratch/baseline_w15/rung0" >> "$D/noclip.log" 2>&1; then
    date '+%F %T' > "$D/NOCLIP_DONE"
else
    date '+%F %T' > "$D/NOCLIP_FAILED"
fi
