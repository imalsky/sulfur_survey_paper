#!/bin/bash
# Run every comparison of the pilot once the Stage 3-5 runs are done, seven at a time on CPUs 28-34.
# usage: analyses.sh
#   Each line of the list below writes one log under logs/; writes logs/analyses.DONE at the end.
set -u
M=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/pilots/miri
SCRIPTS=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/pilot_w39/scripts
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
S=$SCRIPTS
R=$M/runs/rec
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
lc() { ls "$1"/S4_*/ap*/*_LCData.h5; }
flux() { ls "$1"/S3_*/ap*/*_FluxData_seg0000.h5; }
spec() { ls "$1"/S3_*/ap*/*_SpecData.h5; }
F=rec+oldwave
RCAL=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo/ExtendedFigure1_BackgroundModeling_Subtraction/jw02783001001_04103_00001-seg002_mirimage_calints.fits
JOBS=(
    "jump_stats|$S/jump_stats.py $M/runs/rec $M/runs/sig7 $M/runs/sig6 $M/runs/tp6 $M/runs/first $M/runs/nolast"
    "compare_lc_rec|$S/compare_lc.py $(lc $R/Stage4_$F)"
    "compare_lc_rec_native|$S/compare_lc.py $(lc $R/Stage4_rec)"
    "fit_rec_vs_record|$S/compare_fit.py $R/Stage5_${F}_rec"
    "fit_native_vs_record|$S/compare_fit.py $R/Stage5_rec_rec"
    "fit_noyp_vs_record|$S/compare_fit.py $R/Stage5_${F}_noyp"
    "fit_trim10_vs_record|$S/compare_fit.py $R/Stage5_${F}_trim10"
    "step_native|$S/compare_fit.py $R/Stage5_rec_rec $R/Stage5_${F}_rec"
    "step_noyp|$S/compare_fit.py $R/Stage5_${F}_noyp $R/Stage5_${F}_rec"
    "step_trim10|$S/compare_fit.py $R/Stage5_${F}_trim10 $R/Stage5_${F}_rec"
    "step_noyp10|$S/compare_fit.py $R/Stage5_${F}_noyp10 $R/Stage5_${F}_trim10"
    "step_mad|$S/compare_fit.py $R/Stage5_${F}+mad_rec $R/Stage5_${F}_rec"
    "bic_yp|$S/bic_fits.py $R/Stage5_${F}_rec $R/Stage5_${F}_noyp"
    "bic_yp10|$S/bic_fits.py $R/Stage5_${F}_trim10 $R/Stage5_${F}_noyp10"
    "gain_weights_crds|$S/gain_weights.py $(flux $R/Stage3_rec) $(flux $R/Stage3_crds)"
    "gain_weights_g42fix|$S/gain_weights.py $(flux $R/Stage3_rec) $(flux $R/Stage3_g42fix)"
    "check_frames_rec|$S/check_frames.py $(flux $R/Stage3_rec)"
    "mask_rows_both|$S/mask_rows.py $(flux $R/Stage3_rec) $(spec $R/Stage3_rec) $(spec $R/Stage3_clip31)"
    "mask_rows_g42fix|$S/mask_rows.py $(flux $R/Stage3_rec) $(spec $R/Stage3_g42) $(spec $R/Stage3_g42fix)"
    "mask_rows_bg09|$S/mask_rows.py $(flux $R/Stage3_rec) $(spec $R/Stage3_rec) $(spec $R/Stage3_bg09)"
)
G=$M/runs/g08
X=$M/runs/refs1045
RF=$M/runs/reffit2/Stage5_record_noypR
JOBS+=(
    "fit_reffit2_vs_record|$S/compare_fit.py $RF"
    "fit_noyp_vs_reffit2|$S/compare_fit.py $R/Stage5_${F}_noyp $RF"
    "fit_refs1045_vs_record|$S/compare_fit.py $X/Stage5_${F}_rec"
    "fit_refs1045_noyp_vs_reffit2|$S/compare_fit.py $X/Stage5_${F}_noyp $RF"
    "fit_g08_noyp_vs_reffit2|$S/compare_fit.py $G/Stage5_${F}_noyp $RF"
    "step_g08|$S/compare_fit.py $G/Stage5_${F}_rec $R/Stage5_${F}_rec"
    "step_refs1045|$S/compare_fit.py $X/Stage5_${F}_rec $R/Stage5_${F}_rec"
    "step_refs1045_vs_g08|$S/compare_fit.py $X/Stage5_${F}_rec $G/Stage5_${F}_rec"
    "null_tol10|$S/compare_fit.py $R/Stage5_${F}_tol10 $R/Stage5_${F}_rec"
    "null_rp145|$S/compare_fit.py $R/Stage5_${F}_rp145 $R/Stage5_${F}_rec"
    "compare_lc_refs1045|$S/compare_lc.py $(lc $X/Stage4_$F)"
    "compare_lc_g08|$S/compare_lc.py $(lc $G/Stage4_$F)"
    "compare_calints_refs1045_seg2|$S/compare_calints.py $(ls $X/seg2/Stage2/S2_*/*_calints.fits) $RCAL"
    "jump_stats_refs|$S/jump_stats.py $G $X"
)
for arm in crds gainfix both g42 g42fix g42both clip31 bg09; do
    JOBS+=("step_$arm|$S/compare_fit.py $R/Stage5_$arm+oldwave_rec $R/Stage5_${F}_rec")
done
for v in sig7 sig6 tp6 first nolast; do
    JOBS+=("step_$v|$S/compare_fit.py $M/runs/$v/Stage5_${F}_rec $R/Stage5_${F}_rec")
done
JOBS+=("step_sig6_vs_sig7|$S/compare_fit.py $M/runs/sig6/Stage5_${F}_rec $M/runs/sig7/Stage5_${F}_rec")
JOBS+=("step_g42both_vs_g42|$S/compare_fit.py $R/Stage5_g42both+oldwave_rec $R/Stage5_g42+oldwave_rec")
JOBS+=("step_g42fix_vs_g42|$S/compare_fit.py $R/Stage5_g42fix+oldwave_rec $R/Stage5_g42+oldwave_rec")
CPUS=(28 29 30 31 32 33 34)
i=0
for job in "${JOBS[@]}"; do
    name=${job%%|*}
    read -r -a argv <<< "${job#*|}"
    c=${CPUS[$((i % 7))]}
    ( cd $M && taskset -c "$c" $PY -I -B "${argv[@]}" > "$M/logs/$name.log" 2>&1 || echo "FAILED $name" >> "$M/logs/analyses.failed" ) &
    i=$((i + 1))
    [ $((i % 7)) -eq 0 ] && wait
done
wait
date '+%F %T' > "$M/logs/analyses.DONE"
