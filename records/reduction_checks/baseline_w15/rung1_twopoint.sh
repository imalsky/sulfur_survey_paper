#!/bin/bash
# Rung 1 with the jump step's two-point-difference method on every file (minimum_sigclip_groups above the number
# of integrations), then the record's Stage 2-4 files. It measures what the jump method does to the depths.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
B=$P/scratch/baseline_w15
T=$B/rung1_twopoint
RB=$P/records/reduction_checks/baseline_w15/run_baseline.py
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
say() { echo "$(date '+%F %T') $*" >> "$T/run.log"; }
lane() {
    det=$1; cpus=$2
    mkdir -p "$T/ecf_s1_$det" "$T/$det/uncal"
    ln -sf "$B"/rung1/uncal/*_"$det"_uncal.fits "$T/$det/uncal/"
    sed -e "s|^topdir .*|topdir    $T/|" "$B/rung1/ecf/$det/s1/S1_nirspec_WASP-15_$det.ecf" > "$T/ecf_s1_$det/S1_nirspec_WASP-15_$det.ecf"
    echo "minimum_sigclip_groups    100000" >> "$T/ecf_s1_$det/S1_nirspec_WASP-15_$det.ecf"
    OMP_NUM_THREADS=1 timeout 90m taskset -c "$cpus" "$PY" -E -s -c "from eureka.S1_detector_processing import s1_process; s1_process.rampfitJWST('nirspec_WASP-15_$det', ecf_path='$T/ecf_s1_$det/')" >> "$T/logs/s1_$det.log" 2>&1 || { say "FAILED s1 $det"; return 1; }
    say "s1 $det done"
    for st in 2 3 4; do
        OMP_NUM_THREADS=4 timeout 60m taskset -c "$cpus" "$PY" -E -s "$RB" "$T" "$det" $st shipped R100 >> "$T/logs/s${st}_$det.log" 2>&1 || { say "FAILED s$st $det"; return 1; }
        say "s$st $det done"
    done
}
lane nrs1 12-19 & lane nrs2 20-27 & wait
grep -q FAILED "$T/run.log" && date > "$T/FAILED" || date > "$T/DONE"
