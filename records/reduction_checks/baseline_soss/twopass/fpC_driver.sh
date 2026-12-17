#!/bin/bash
# First-pass candidate C: A with the yaml key centroids set for every stage (run_DMS.py passes the one key to Stages
# 1, 2 and 3), as a full first pass from raw data. The file is A's TracingStep csv, a stand-in: no source names the
# file the record's first pass would have used.
#
# usage: fpC_driver.sh TWOPASS_DIR RECORD_REDUCTION_DIR
#
# Config variant_centroids.yaml (firstpass_A.yaml with centroids set; made by variants_driver.sh), work folder fpC.
# Parts 1a 1b 2 with --first-pass (pixel flags, centroids csv and lcestimate written), then part 3 (Stage 3 reads
# the yaml's centroids). Writes TWOPASS_DIR/markers/fpC.DONE or fpC.FAILED.
set -Eeuo pipefail
T=$1
R=$2
mkdir -p "$T/markers"
rm -f "$T/markers/fpC.DONE" "$T/markers/fpC.FAILED"
trap 'echo "failed at line $LINENO" > "$T/markers/fpC.FAILED"' ERR
bash "$T/run_pass.sh" "$T/fpC" "$T/variant_centroids.yaml" "1a 1b 2" --first-pass --record-yaml "$R/run_DMS.yaml"
bash "$T/run_pass.sh" "$T/fpC" "$T/variant_centroids.yaml" 3
date -Is > "$T/markers/fpC.DONE"
