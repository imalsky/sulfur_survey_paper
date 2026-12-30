#!/bin/bash
# Make one variant tree: a copy of the frozen driver (code/) with its own data tree, so the driver writes only here.
# usage: setup_variant.sh NAME
# The real data/ is reached read-only through two links (reference files, published spectra); the target folder,
# with uncal linked to the shared download, is this variant's own.
set -euo pipefail
T=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
V=$T/v/$1
mkdir -p $V/data/inhouse_reductions/WASP-96b/logs $V/records
cp -r $T/frozen/code $V/code
ln -sfn $P/data/reduction_reference_files $V/data/reduction_reference_files
ln -sfn $P/records/published_spectra $V/records/published_spectra
ln -sfn $T/uncal $V/data/inhouse_reductions/WASP-96b/uncal
echo "$V"
