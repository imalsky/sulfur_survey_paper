#!/bin/bash
# Write each host's interpolated model with the driver's prefetch_ld.py, then run band_rows.py on every bins file
# of the ten G395 visits (science and publication grids), stagger_truth.py on every science bins file, and
# depth_response.py. usage: run.sh WORKDIR CPUS
set -eu
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
L=$P/data/reduction_reference_files/exotic_ld_data
H=$P/records/reduction_checks/ld_grids/band_rows
W=$1
CPUS=$2
export OMP_NUM_THREADS=1
mkdir -p "$W/models" "$H/logs"
# hosts.txt: target, [M/H], Teff, log g, ExoTiC-LD mode, period (d): the values of code/reduction_pipeline/targets.toml
: > "$W/truth_jobs.txt"
while read -r t feh teff logg mode per; do
    taskset -c "$CPUS" "$PY" -I "$P/code/reduction_pipeline/prefetch_ld.py" "$L" mps1 "$feh" "$teff" "$logg" "$mode" \
        "$W/models/$t.txt" > "$H/logs/prefetch_$t.log" 2>&1
    for det in nrs1 nrs2; do
        for v in pub sci; do
            b=$P/data/inhouse_reductions/$t/$det/bins_$v.txt
            [ -f "$b" ] || continue
            echo "$t-$det-$v $b $W/models/$t.txt $L $mode"
            [ "$v" = sci ] && echo "$t-$det-sci $L $W/models/$t.txt $b $mode $feh $teff $logg \
$P/data/inhouse_reductions/$t/orbit.json $det $per" >> "$W/truth_jobs.txt"
        done
    done
done < "$H/hosts.txt" > "$W/jobs.txt"
njobs=$(env -u OMP_NUM_THREADS taskset -c "$CPUS" nproc)  # nproc obeys OMP_NUM_THREADS
taskset -c "$CPUS" xargs -P "$njobs" -L 1 \
    sh -c '"$0" -E -s "$1/band_rows.py" "$2" "$3" "$4" "$5" "$6" > "$1/logs/$2.log" 2>&1' "$PY" "$H" < "$W/jobs.txt"
taskset -c "$CPUS" xargs -P "$njobs" -L 1 \
    sh -c '"$0" -E -s "$1/stagger_truth.py" "$2" "$3" "$4" "$5" "$6" "$7" "$8" "$9" "${10}" "${11}" "${12}" \
        > "$1/logs/truth_$2.log" 2>&1' "$PY" "$H" < "$W/truth_jobs.txt"
taskset -c "$CPUS" "$PY" -E -s "$H/depth_response.py" > "$H/logs/depth_response.log" 2>&1
