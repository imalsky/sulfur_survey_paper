#!/bin/bash
# Build one sandbox per Stage 1-3 variant of the WASP-107b MIRI LRS visit: a copy of the driver at 8834282 (equal to
# the production code) whose PAPER, and so PRODUCTS, lies in the scratch folder, with links to the raw uncal files
# and to the read-only inputs (published spectra, reference files). Each variant is ONE change from production:
#   ctrl    production recipe (Stages 1-4 rerun, to measure every variant against)
#   jump2pt Dyrek et al. 2024 Methods 1.2: cosmic rays at 5 sigma; jwst 1.8.5 had only the two-point difference, so
#           minimum_sigclip_groups is set above the 456 integrations of a segment (two-point method)
#   rscd4   Dyrek Methods 1.2: the first four groups (RSCD) flagged DO_NOT_USE in every integration: the RSCD step on,
#           with a copy of jwst_miri_rscd_0022 whose SLITLESSPRISM FASTR1 row is 4 and 4 (pmap 1535 says 5 and 7)
#   lin     Dyrek Methods 1.2 and Suppl. Inf. 1.4: the custom linearity file, as released in the Welbanks et al. 2024
#           record (Zenodo 10780449, MIRI_LRS_ECFs/jwst_miri_linearity_slitless_pmap1084_WASP107b.fits)
#   hw4     Dyrek Methods 1.2: extraction half-width 4 (ours 5); Stage 3 only, on ctrl's Stage 2
#   bgmed   Dyrek Methods 1.2 "a median value was taken": bg_method median (ours mean); Stage 3 only
#   bga     Dyrek's region, read as 7 columns each side next to our exclusion zone: xwindow [18, 55], bg_hw 11
#           (background columns 18-24 and 48-54; ours 11-24 and 48-59), with median; Stage 3 only
#   bgb     Dyrek's region, read as the 7 outermost columns each side (as CASCADe's 12-19 and 52-59): xwindow
#           [12, 61], bg_hw 17 (background columns 12-18 and 54-60), with median; Stage 3 only
# usage: setup.sh VARIANT
set -euo pipefail
v=$1
PAPER=/home/imalsky/VULCAN_Project/sulfur_survey_paper
S=$PAPER/scratch/par/w107_miri_s13
HERE=$PAPER/records/reduction_checks/miri_pass_bar_traces/wasp107b/stage13
FROZEN=$PAPER/scratch/frozen/8834282/code/reduction_pipeline
root=$S/$v
[ -e "$root" ] && { echo "$root exists"; exit 1; }
mkdir -p "$root/code" "$root/records" "$root/data/inhouse_reductions/WASP-107b_MIRI_LRS"
cp -r "$FROZEN" "$root/code/reduction_pipeline"
rm -rf "$root/code/reduction_pipeline/__pycache__" "$root/code/reduction_pipeline/tests"
ln -s "$PAPER/records/published_spectra" "$root/records/published_spectra"
ln -s "$PAPER/data/reduction_reference_files" "$root/data/reduction_reference_files"
ln -s "$PAPER/data/inhouse_reductions/WASP-107b_MIRI_LRS/uncal" "$root/data/inhouse_reductions/WASP-107b_MIRI_LRS/uncal"
D=$root/code/reduction_pipeline
T=$D/templates/miri
sub() {  # file, old, new: replace one line exactly once
  n=$(grep -c -F -- "$2" "$1" || true)
  [ "$n" = 1 ] || { echo "expected one '$2' in $1, found $n"; exit 1; }
  python3 -c "import sys; p,o,n=sys.argv[1:]; t=open(p).read(); open(p,'w').write(t.replace(o,n))" "$1" "$2" "$3"
}
case $v in
  ctrl) ;;
  jump2pt)
    sub "$T/S1.ecf" "jump_rejection_threshold 7.0" "jump_rejection_threshold 5.0"
    sub "$T/S1.ecf" 'minimum_sigclip_groups   $min_file_integrations' "minimum_sigclip_groups   1000000" ;;
  rscd4)
    sub "$T/S1.ecf" "skip_rscd           True" "skip_rscd           False"
    cp "$HERE/rscd_4groups.fits" "$D/rscd_4groups.fits" ;;
  lin)
    printf '\ncustom_linearity    True\nlinearity_file      %s\n' \
      "$PAPER/records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults/MIRI_LRS_ECFs/jwst_miri_linearity_slitless_pmap1084_WASP107b.fits" \
      >> "$T/S1.ecf" ;;
  hw4) sub "$T/S3.ecf" "spec_hw             5 " "spec_hw             4 " ;;
  bgmed) sub "$T/S3.ecf" "bg_method           mean" "bg_method           median" ;;
  bga)
    sub "$T/S3.ecf" "bg_method           mean" "bg_method           median"
    sub "$D/targets.toml" "xwindow = [11, 60]           # detector columns" "xwindow = [18, 55]           # detector columns" ;;
  bgb)
    sub "$T/S3.ecf" "bg_method           mean" "bg_method           median"
    sub "$D/targets.toml" "xwindow = [11, 60]           # detector columns" "xwindow = [12, 61]           # detector columns"
    sub "$D/targets.toml" "bg_hw = 11" "bg_hw = 17" ;;
  dyrek_s1)  # Dyrek's three stated Stage 1 choices together: jump2pt + rscd4 + lin
    sub "$T/S1.ecf" "jump_rejection_threshold 7.0" "jump_rejection_threshold 5.0"
    sub "$T/S1.ecf" 'minimum_sigclip_groups   $min_file_integrations' "minimum_sigclip_groups   1000000"
    sub "$T/S1.ecf" "skip_rscd           True" "skip_rscd           False"
    cp "$HERE/rscd_4groups.fits" "$D/rscd_4groups.fits"
    printf '\ncustom_linearity    True\nlinearity_file      %s\n' \
      "$PAPER/records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults/MIRI_LRS_ECFs/jwst_miri_linearity_slitless_pmap1084_WASP107b.fits" \
      >> "$T/S1.ecf" ;;
  dyrek_s13)  # dyrek_s1's Stage 2 with Dyrek's Stage 3: half-width 4 and the bga background (Stage 3 only)
    sub "$T/S3.ecf" "spec_hw             5 " "spec_hw             4 "
    sub "$T/S3.ecf" "bg_method           mean" "bg_method           median"
    sub "$D/targets.toml" "xwindow = [11, 60]           # detector columns" "xwindow = [18, 55]           # detector columns" ;;
  dyrek_s13b)  # as dyrek_s13 with the bgb reading of the background region
    sub "$T/S3.ecf" "spec_hw             5 " "spec_hw             4 "
    sub "$T/S3.ecf" "bg_method           mean" "bg_method           median"
    sub "$D/targets.toml" "xwindow = [11, 60]           # detector columns" "xwindow = [12, 61]           # detector columns"
    sub "$D/targets.toml" "bg_hw = 11" "bg_hw = 17" ;;
  *) echo "unknown variant $v"; exit 1 ;;
esac
diff -r "$FROZEN" "$D" -x __pycache__ -x tests > "$root/changes.diff" || true
echo "$v ready: changes in $root/changes.diff"
