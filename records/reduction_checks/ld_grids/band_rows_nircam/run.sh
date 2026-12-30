#!/bin/bash
# NIRCam limb-darkening known-answer test: bins and orbits, node check, each host's interpolated MPS-ATLAS model
# (the driver's prefetch_ld.py, output here), stagger_truth_nircam.py on every case, then the summary.
# usage: run.sh    (CPUs 66-67; a dead proxy makes any ExoTiC-LD download fail instead of fetching)
set -eu
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
L=$P/data/reduction_reference_files/exotic_ld_data
R=$P/records/published_spectra/raw
E=$R/zenodo_25105532_WASP-80b_NIRCam_MIRI_ecf/unpacked/final_EurekaResults/final_EurekaResults/EurekaSpectra
W=$P/scratch/ld_nircam
CPUS=66-67
export OMP_NUM_THREADS=1 https_proxy=http://127.0.0.1:9 http_proxy=http://127.0.0.1:9 HTTPS_PROXY=http://127.0.0.1:9
cd "$W"
mkdir -p "$W/logs" "$W/bands" "$W/models"
taskset -c $CPUS "$PY" -I "$W/make_bins.py" "$W" "$P/records/planet_parameters/reduction_params.csv" \
    "$P/scratch/pilots/nircam/record/ZENODO/4_TRANSMISSION_SPECTRA/Fixed_LimbDarkening/NIRCam_F322W2/R100.csv" \
    "$R/HD189733b/HD_189733_b_3.11185_5532_1.tbl" \
    "$R/zenodo_11459715_HD189733b_NIRCam_Fu2024/unpacked/HD189733b_JWST_data_model/zenodo/Data/transit spectrum/HD189733b_NIRCam_spectrum.txt" \
    "$R/HD209458b/HD_209458_b_3.11218_5413_50.tbl" \
    "$E/Bell_WASP80b_F322W2_dl015_Bell_v2.dat" "$E/Bell_WASP80b_F444W_dl015_Bell_v2.dat" > "$W/logs/make_bins.log" 2>&1
taskset -c $CPUS "$PY" -E -s "$W/nodes.py" "$L" "$W/cases.txt" > "$W/logs/nodes.log" 2>&1
# WASP-80b again with the 5000 K Stagger node as the truth, to show how the errors move with the truth star
grep '^WASP-80b' "$W/cases.txt" | awk '{print $1"_t5000", $2, $3, "0.0 5000 4.5", $7}' > "$W/cases_extra.txt"
: > "$W/jobs.txt"
for f in cases.txt cases_extra.txt; do
    while read -r label host filt mh teff logg per; do
        [ "$filt" = f322w2 ] && mode=JWST_NIRCam_F322W2 || mode=JWST_NIRCam_F444
        [ -f "$W/models/$host.txt" ] || taskset -c $CPUS "$PY" -I "$P/code/reduction_pipeline/prefetch_ld.py" "$L" mps1 \
            "$mh" "$teff" "$logg" JWST_NIRCam_F322W2 "$W/models/$host.txt" > "$W/logs/prefetch_$host.log" 2>&1
        echo "$label $L $W/models/$host.txt $W/bins/${label%_t5000}.txt $mode $mh $teff $logg \
$W/orbits/$host.json $filt $per $W/bands/$label.csv" >> "$W/jobs.txt"
    done < "$W/$f"
done
taskset -c $CPUS xargs -P 2 -L 1 \
    sh -c '"$0" -E -s "$1/stagger_truth_nircam.py" "$2" "$3" "$4" "$5" "$6" "$7" "$8" "$9" "${10}" "${11}" "${12}" \
        "${13}" > "$1/logs/truth_$2.log" 2>&1' "$PY" "$W" < "$W/jobs.txt"
taskset -c $CPUS "$PY" -E -s "$W/summarize.py" "$W" "$W/logs/summary.csv" > "$W/logs/summary.log" 2>&1
echo RUN_DONE
