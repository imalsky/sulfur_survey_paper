#!/bin/bash
# dlane.sh CPUS SEED...: the closest replica (N) on raw files dithered by +-1 DN, one seed after another
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace; O=data/inhouse_reductions/LTT9779b; c=$1; shift
for s in "$@"; do V=$W/D$s; mkdir -p "$V/$O/nrs2" || exit 1; cp -r $W/N/code "$V/"
  for l in records data/published_spectra data/reduction_reference_files; do cp -P $W/N/$l "$V/$l"; done; cp $W/N/$O/orbit.json "$V/$O/"
  taskset -c $c /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $W/dither.py $s "$V/$O/uncal" || exit 1
  sed -i -E 's/^ncpu = 8  /ncpu = 12  /' "$V/code/reduction_pipeline/targets.toml"
  bash $W/run.sh D$s $c 1 2 || exit 1
  rm -f "${V:?}"/"${O:?}"/uncal/*_uncal.fits "${V:?}"/"${O:?}"/nrs2/Stage1/*/*_rateints.fits
  bash $W/run.sh D$s $c 3 4 || exit 1
  rm -f "${V:?}"/"${O:?}"/nrs2/Stage2/*/*_calints.fits; echo "D$s finished $(date +%T)"
done
