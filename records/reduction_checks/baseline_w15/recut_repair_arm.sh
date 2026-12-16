#!/bin/bash
# The bins that moved between cuts in recut_test.sh sit on NRS1 columns with unflagged hot pixels. Do they still
# move with the survey's two Eureka! repairs on (arm "both")? Stage 1 output of the re-cut test is reused.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
T=$P/scratch/baseline_w15/recut
RD=$P/records/reduction_checks/baseline_w15
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
say() { echo "$(date '+%F %T') $*" >> "$T/run_both.log"; }

job() {  # rule_cut cpus
    run=$T/$1; cpus=$2; det=nrs1
    OMP_NUM_THREADS=4 timeout 60m taskset -c "$cpus" "$PY" -E -s "$RD/run_baseline.py" "$run" $det 2 shipped R100 >> "$T/logs/$1_${det}_both.log" 2>&1 || { say "FAILED s2 $1"; return 1; }
    for st in 3 4; do
        OMP_NUM_THREADS=4 timeout 60m taskset -c "$cpus" "$PY" -E -s "$RD/run_baseline.py" "$run" $det $st both R100 >> "$T/logs/$1_${det}_both.log" 2>&1 || { say "FAILED s$st $1"; return 1; }
    done
    e4=$run/ecf/$det/s4_both_R100; e5=$run/ecf/$det/s4_bothsig5_R100; mkdir -p "$e5"
    sed -e 's|^sigma .*|sigma    5|' -e 's|Stage4_both_R100|Stage4_bothsig5_R100|' "$e4/S4_nirspec_WASP-15_$det.ecf" > "$e5/S4_nirspec_WASP-15_$det.ecf"
    OMP_NUM_THREADS=4 timeout 60m taskset -c "$cpus" "$PY" -E -s -c "from eureka.S4_generate_lightcurves import s4_genLC; s4_genLC.genlc('nirspec_WASP-15_$det', ecf_path='$e5/')" >> "$T/logs/$1_${det}_both.log" 2>&1 || { say "FAILED s4sig5 $1"; return 1; }
    rm -rf "$run/$det/Stage2"
    say "$1 $det both done"
}
job clip6_A 12-19 &
job clip6_D 20-27 &
job two10_A 28-35 &
job two10_B 36-43 &
wait
grep -q FAILED "$T/run_both.log" && date > "$T/FAILED_BOTH" || date > "$T/DONE_BOTH"
