#!/bin/bash
# Check of the driver on kept Stage 3-4 products: white-light fit, Stage 5 on both grids and the comparison for
# HAT-P-12b (one detector) and WASP-39b (two detectors, one tilt event), in a scratch tree so that the products in
# data/inhouse_reductions/<Planet>/ are not touched. Run as a user unit; old_against_new.py then writes the result here.
set -u
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
S=$P/scratch/driver_test
T=$S/data/inhouse_reductions  # the driver finds products two levels above itself
D=$S/code/reduction_pipeline
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
rm -rf "$S" && mkdir -p "$T" "$S/code" && cp -r "$P/code/reduction_pipeline" "$D" || exit 1
for t in HAT-P-12b WASP-39b; do
    for d in "$P/data/inhouse_reductions/$t"/nrs?; do
        det=$(basename "$d")
        run=$(ls -td "$d"/Stage3/S3_* | head -1)
        mkdir -p "$T/$t/$det/Stage3/$(basename "$run")" "$T/$t/logs" || exit 1
        ln -s "$run"/* "$T/$t/$det/Stage3/$(basename "$run")/"
        # a real file, not the link: writing through the link would change the kept product's marker
        rm -f "$T/$t/$det/Stage3/$(basename "$run")/STAGE3_COMPLETE"
        echo "driver check" > "$T/$t/$det/Stage3/$(basename "$run")/STAGE3_COMPLETE"
        ln -s "$d/Stage4_sci" "$d/Stage4_pub" "$T/$t/$det/"
        cp "$d"/bins_*.txt "$T/$t/$det/"
    done
done
run() {
    local t=$1 cpus=$2 v
    taskset -c "$cpus" "$PY" -E -s "$D/white_fit.py" "$t" > "$T/$t/logs/white_fit.log" 2>&1 || { echo "$t white FAILED" > "$T/$t.result"; return 1; }
    for v in sci pub; do
        taskset -c "$cpus" "$PY" -E -s "$D/reduce.py" "$t" s5 "$v" > "$T/$t/logs/stage5_$v.log" 2>&1 || { echo "$t s5 $v FAILED" > "$T/$t.result"; return 1; }
    done
    taskset -c "$cpus" "$PY" -E -s "$D/compare.py" "$t" > "$T/$t/logs/compare.log" 2>&1
    echo "$t compare rc=$?" > "$T/$t.result"
}
run HAT-P-12b 8-37 &
run WASP-39b 38-67 &
wait
date '+%F %T' > "$S/ALL_DONE"
