#!/bin/bash
# s1var.sh NAME CPUS "sed expression on S1.ecf" ["sed expression on targets.toml"]: Stages 1-4 of the closest replica (N) with one Stage 1 setting changed
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace; n=$1; c=$2; V=$W/$n; O=data/inhouse_reductions/LTT9779b
mkdir -p $V/$O/nrs2 || exit 1; cp -r $W/N/code $V/
for l in records data/published_spectra data/reduction_reference_files; do cp -P $W/N/$l $V/$l; done
ln -s $W/uncal $V/$O/uncal; cp $W/N/$O/orbit.json $V/$O/
sed -i -E "$3" $V/code/reduction_pipeline/templates/nirspec/S1.ecf
[ -n "$4" ] && sed -i -E "$4" $V/code/reduction_pipeline/targets.toml
diff -r $W/N/code $V/code | grep '^[<>]'
bash $W/run.sh $n $c 1 2 || exit 1
rm -f $V/$O/nrs2/Stage1/*/*_rateints.fits
bash $W/run.sh $n $c 3 4 || exit 1
rm -f $V/$O/nrs2/Stage2/*/*_calints.fits
echo "$n finished $(date +%T)"
