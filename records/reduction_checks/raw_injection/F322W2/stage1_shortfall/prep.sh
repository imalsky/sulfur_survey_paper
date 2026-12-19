#!/bin/bash
# cut seg009 ints 75..194, write placeholder inputs and inject a flat 1 % (as run_stage1_check.sh F322W2)
set -Eeuo pipefail
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
R=$P/records/reduction_checks/raw_injection
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
T=$P/scratch/par/nircam_s1/work
seg=jw01274002001_04103_00001-seg009_nrcalong_uncal.fits
run() { taskset -c 78,79 $PY -E -s "$@"; }
[ -f $T/orig/uncal/$seg ] || run $R/cut_uncal.py cut $P/data/inhouse_reductions/HD209458b_F322W2/uncal/$seg $T/orig/uncal/$seg 75 120
run $R/stage1_check.py inputs $T/inputs 15 1709 nrcalong $($PY -c "print(2451659.93742 - 2400000.5)") 8.81 86.71 0.12086
C=/scratch/imalsky/crds_cache/references/jwst/nircam
rm -f $T/inj/uncal/*
run $R/inject_uncal.py $T/orig/uncal/$seg $T/inj/uncal/$seg --depth-table $T/inputs/flat_1pct.csv \
    --ld-table $T/inputs/ld.csv --specdata $T/inputs/specdata.h5 --orbit $T/inputs/orbit.json --detector nrcalong \
    --period 3.52474859 --superbias $C/jwst_nircam_superbias_0211.fits --linearity $C/jwst_nircam_linearity_0052.fits \
    --saturation $C/jwst_nircam_saturation_0097.fits --seed 2062 --xd-window 5 64
