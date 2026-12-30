#!/bin/bash
# Build the baseline exoTEDRF environment with uv (no conda). Repeatable.
set -euo pipefail
export TMPDIR=/home/imalsky/tmp
ENV=/home/imalsky/VULCAN_Project/.exotedrf-env-baseline
YML=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/environments/exotedrf.yml
OUT=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_soss/env_baseline
WORK=/home/imalsky/tmp/exotedrf_build
mkdir -p "$WORK" "$OUT"
cd "$WORK"
# pip section of the yml (lines "      - name==ver" after "  - pip:") -> requirements file (the yml is only read)
awk '/^  - pip:/{p=1;next} p && /^      - /{sub(/^      - /,""); print}' "$YML" > "$WORK/requirements_record.txt"
taskset -c 43 uv venv --clear --python 3.10 "$ENV"
# The record is not pip-consistent (exouprf==1.0.1 requires numpy==1.24.4, record has 1.24.3), so a resolved install fails.
# Every package is pinned in the record, so install exactly that set without dependency resolution.
taskset -c 43 uv pip install --python "$ENV/bin/python" --no-deps -r "$WORK/requirements_record.txt"
# setuptools is a conda-section package in the record (setuptools=74.1.2); jwst imports pkg_resources, so it is needed (uv venv does not install it).
taskset -c 43 uv pip install --python "$ENV/bin/python" --no-deps setuptools==74.1.2
taskset -c 43 uv pip freeze --python "$ENV/bin/python" > "$OUT/freeze.txt"
