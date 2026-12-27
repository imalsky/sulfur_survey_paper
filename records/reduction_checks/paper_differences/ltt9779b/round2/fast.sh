#!/bin/bash
# fast.sh CPUS "NAME|sed on S1.ecf|sed on S3.ecf|sed on targets.toml"...: Stages 1-4 on segment 5 only (196 integrations of the paper's window), one variant after another
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace; O=data/inhouse_reductions/LTT9779b; c=$1; shift
for a in "$@"; do IFS='|' read -r n s1 s3 tt <<< "$a"; V=$W/fast/$n
  mkdir -p "$V/$O/nrs2" || exit 1; cp -r $W/N/code "$V/"
  for l in records data/published_spectra data/reduction_reference_files; do cp -P $W/N/$l "$V/$l"; done
  cp $W/N/$O/orbit.json "$V/$O/"; ln -s $W/uncal5 "$V/$O/uncal"
  [ -n "$s1" ] && sed -i -E "$s1" "$V/code/reduction_pipeline/templates/nirspec/S1.ecf"
  [ -n "$s3" ] && sed -i -E "$s3" "$V/code/reduction_pipeline/templates/nirspec/S3.ecf"
  [ -n "$tt" ] && sed -i -E "$tt" "$V/code/reduction_pipeline/targets.toml"
  echo "== $n"; diff -r $W/N/code "$V/code" | grep '^[>]'
  bash $W/run.sh fast/$n $c 1 2 3 4 || echo "$n FAILED"
done; echo "lane finished $(date +%T)"
