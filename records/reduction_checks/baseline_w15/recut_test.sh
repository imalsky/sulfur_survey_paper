#!/bin/bash
# Does the cosmic-ray step depend on how the visit is cut into files? WASP-15b from raw data, three rules for the
# jump step, three cuts of the same data, both detectors; then the record's Stage 2-4 files.
#   rules: clip6  = sigma clipping across integrations (the default method), threshold 6
#          clip10 = the same, threshold 10 (the survey template's value)
#          two10  = two-point difference on every file (minimum_sigclip_groups above the file length), threshold 10
#   cuts:  A = the archive's files (230, 230, 225 integrations); B = 343, 342; C = five files of 137
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
B=$P/scratch/baseline_w15
T=$B/recut
RD=$P/records/reduction_checks/baseline_w15
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
say() { echo "$(date '+%F %T') $*" >> "$T/run.log"; }

for det in nrs1 nrs2; do
    [ -d "$T/uncal_B_$det" ] || taskset -c 36-43 "$PY" -E -s "$RD/recut_uncal.py" "$T/uncal_B_$det" 343,342 "$B"/rung1/uncal/*_"$det"_uncal.fits >> "$T/logs/recut.log" 2>&1 || { say "FAILED recut B $det"; exit 1; }
    [ -d "$T/uncal_C_$det" ] || taskset -c 36-43 "$PY" -E -s "$RD/recut_uncal.py" "$T/uncal_C_$det" 137,137,137,137,137 "$B"/rung1/uncal/*_"$det"_uncal.fits >> "$T/logs/recut.log" 2>&1 || { say "FAILED recut C $det"; exit 1; }
done
say "raw files re-cut"

job() {  # rule cut det cpus
    rule=$1; cut=$2; det=$3; cpus=$4; run=$T/${rule}_$cut
    [ -e "$run/S4_DONE_$det" ] && return 0
    mkdir -p "$run/ecf_s1_$det" "$run/$det/uncal"
    if [ "$cut" = A ]; then src=$B/rung1/uncal; else src=$T/uncal_${cut}_$det; fi
    ln -sf "$src"/*_"${det}"_uncal.fits "$run/$det/uncal/"
    ecf=$run/ecf_s1_$det/S1_nirspec_WASP-15_$det.ecf
    thr=${rule#clip}; thr=${thr#two}
    sed -e "s|^topdir .*|topdir    $run/|" -e "s|^jump_rejection_threshold .*|jump_rejection_threshold  $thr.0|" "$B/rung1/ecf/$det/s1/S1_nirspec_WASP-15_$det.ecf" > "$ecf"
    case $rule in two*) echo "minimum_sigclip_groups    100000" >> "$ecf";; esac
    OMP_NUM_THREADS=1 timeout 90m taskset -c "$cpus" "$PY" -E -s -c "from eureka.S1_detector_processing import s1_process; s1_process.rampfitJWST('nirspec_WASP-15_$det', ecf_path='$run/ecf_s1_$det/')" >> "$T/logs/${rule}_${cut}_${det}_s1.log" 2>&1 || { say "FAILED s1 $rule $cut $det"; return 1; }
    for st in 2 3 4; do
        OMP_NUM_THREADS=4 timeout 60m taskset -c "$cpus" "$PY" -E -s "$RD/run_baseline.py" "$run" "$det" $st shipped R100 >> "$T/logs/${rule}_${cut}_${det}_s$st.log" 2>&1 || { say "FAILED s$st $rule $cut $det"; return 1; }
    done
    # the survey's 5 sigma clip of the binned light curves, beside the 3 sigma clip of the published products
    e4=$run/ecf/$det/s4_shipped_R100; e5=$run/ecf/$det/s4_shippedsig5_R100; mkdir -p "$e5"
    sed -e 's|^sigma .*|sigma    5|' -e 's|Stage4_shipped_R100|Stage4_shippedsig5_R100|' "$e4/S4_nirspec_WASP-15_$det.ecf" > "$e5/S4_nirspec_WASP-15_$det.ecf"
    OMP_NUM_THREADS=4 timeout 60m taskset -c "$cpus" "$PY" -E -s -c "from eureka.S4_generate_lightcurves import s4_genLC; s4_genLC.genlc('nirspec_WASP-15_$det', ecf_path='$e5/')" >> "$T/logs/${rule}_${cut}_${det}_s4sig5.log" 2>&1 || { say "FAILED s4 sig5 $rule $cut $det"; return 1; }
    rm -rf "$run/$det/Stage2"
    date > "$run/S4_DONE_$det"; say "$rule $cut $det done"
}
lane() {  # cpus, then jobs as rule:cut:det
    cpus=$1; shift
    for j in "$@"; do IFS=: read -r rule cut det <<< "$j"; job "$rule" "$cut" "$det" "$cpus"; done
}
lane 28-35 clip6:A:nrs1 clip6:B:nrs1 clip6:C:nrs1 two10:A:nrs1 clip10:C:nrs2 &
lane 36-43 clip6:A:nrs2 clip6:B:nrs2 clip6:C:nrs2 two10:B:nrs1 &
( until [ -e "$B/rung1_twopoint/DONE" ] || [ -e "$B/rung1_twopoint/FAILED" ]; do sleep 30; done
  lane 12-19 clip10:A:nrs1 clip10:B:nrs1 clip10:C:nrs1 two10:C:nrs1 two10:A:nrs2 &
  lane 20-27 clip10:A:nrs2 clip10:B:nrs2 two10:B:nrs2 two10:C:nrs2 &
  wait ) &
wait
grep -q FAILED "$T/run.log" && date > "$T/FAILED" || date > "$T/DONE"
