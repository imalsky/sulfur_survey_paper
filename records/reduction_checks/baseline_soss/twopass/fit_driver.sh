#!/bin/bash
# Least-squares fit of the second pass's Stage 3 with the record's fit settings (fit_lightcurves.py), then the depth
# comparisons with the replica's and the record-Stage-3 fits (compare_fits.py). Writes TWOPASS_DIR/markers/fit.DONE.
#
# usage: fit_driver.sh TWOPASS_DIR RECORD_REDUCTION_DIR REPLICA_FIT_DIR SPECTRACE_FITS
#   REPLICA_FIT_DIR holds exotic_ld_data/, fit_record_stage3.csv and fit_replica_stage3.csv from the replica.
set -euo pipefail
T=$1
R=$2
FIT=$3
SPECTRACE=$4
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
export TMPDIR=/home/imalsky/tmp
P=/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python
S3="$T/sp/pipeline_outputs_directory/Stage3/GSC 03033-00706_box_spectra_fullres.fits"
mkdir -p "$T/fit" "$T/markers"
rm -f "$T/markers/fit.DONE"
cd "$T"
/usr/bin/time -v taskset -c 35 "$P" -E -s "$T/fit_lightcurves.py" "$S3" "$T/fit/fit_secondpass_stage3.csv" \
    --ld-data "$FIT/exotic_ld_data" --spectrace "$SPECTRACE" --transspec "$R/fit_lcurves/transspec.csv" \
    > "$T/logs/fit_secondpass_stage3.log" 2>&1
taskset -c 35 "$P" -I "$T/compare_fits.py" "$T/fit/fit_secondpass_stage3.csv" "$FIT/fit_record_stage3.csv" \
    --names secondpass,record-stage3 > "$T/logs/fit_secondpass_vs_record_lsq.log" 2>&1
taskset -c 35 "$P" -I "$T/compare_fits.py" "$T/fit/fit_secondpass_stage3.csv" "$FIT/fit_replica_stage3.csv" \
    --names secondpass,replica > "$T/logs/fit_secondpass_vs_replica_lsq.log" 2>&1
date -Is > "$T/markers/fit.DONE"
