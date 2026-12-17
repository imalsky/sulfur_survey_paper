#!/bin/bash
# The two first-pass candidates: Stage 1 once (it is the same for A and B), Stages 2 and 3 for each.
#
# usage: firstpass_driver.sh TWOPASS_DIR RECORD_REDUCTION_DIR
#
# A = firstpass_A.yaml (integration-level 1/f run, as the record's standard yaml), work folder fpA.
# B = firstpass_B.yaml (integration-level 1/f skipped, the exoTEDRF 2.0.0 default), work folder fpB, reading fpA's
# Stage 1 output through a link. Stage 3 of each takes that candidate's own TracingStep centroids. Writes
# TWOPASS_DIR/markers/firstpass.DONE or firstpass.FAILED.
set -Eeuo pipefail
T=$1
R=$2
mkdir -p "$T/markers"
rm -f "$T/markers/firstpass.DONE" "$T/markers/firstpass.FAILED"
trap 'echo "failed at line $LINENO" > "$T/markers/firstpass.FAILED"' ERR
PATHS=centroids,crds_cache_path,input_dir,outlier_maps,soss_background_file,soss_timeseries
bash "$T/run_pass.sh" "$T/fpA" "$T/firstpass_A.yaml" "1a 1b 2" --first-pass --record-yaml "$R/run_DMS.yaml"
CA=$(ls "$T"/fpA/pipeline_outputs_directory/Stage2/*_centroids.csv)
bash "$T/run_pass.sh" "$T/fpA" "$T/firstpass_A.yaml" 3 --stage3-centroids "$CA"
mkdir -p "$T/fpB/pipeline_outputs_directory"
ln -sfn "$T/fpA/pipeline_outputs_directory/Stage1" "$T/fpB/pipeline_outputs_directory/Stage1"
bash "$T/run_pass.sh" "$T/fpB" "$T/firstpass_B.yaml" 2 --first-pass --record-yaml "$R/run_DMS.yaml" \
    --allow-changed "$PATHS,OneOverFStep_int"
CB=$(ls "$T"/fpB/pipeline_outputs_directory/Stage2/*_centroids.csv)
bash "$T/run_pass.sh" "$T/fpB" "$T/firstpass_B.yaml" 3 --stage3-centroids "$CB"
date -Is > "$T/markers/firstpass.DONE"
