#!/bin/bash
# full.sh NAME CPUS SED_S1 SED_S3 SED_TARGETS: the closest replica (N) with these settings changed, on all the paper's integrations, Stages 1-4
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace; O=data/inhouse_reductions/LTT9779b; n=$1; c=$2; V=$W/$n
mkdir -p "$V/$O/nrs2" || exit 1; cp -r $W/N/code "$V/"
for l in records data/published_spectra data/reduction_reference_files; do cp -P $W/N/$l "$V/$l"; done
ln -s $W/uncal "$V/$O/uncal"; cp $W/N/$O/orbit.json "$V/$O/"
[ -n "$3" ] && sed -i -E "$3" "$V/code/reduction_pipeline/templates/nirspec/S1.ecf"
[ -n "$4" ] && sed -i -E "$4" "$V/code/reduction_pipeline/templates/nirspec/S3.ecf"
sed -i -E 's/^ncpu = 8  /ncpu = 16  /' "$V/code/reduction_pipeline/targets.toml"
[ -n "$5" ] && sed -i -E "$5" "$V/code/reduction_pipeline/targets.toml"
diff -r $W/N/code "$V/code" | grep '^[>]'
bash $W/run.sh $n $c 1 2 3 4; echo "$n finished $(date +%T)"
