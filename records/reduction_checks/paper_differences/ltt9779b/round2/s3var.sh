#!/bin/bash
# s3var.sh NAME CPUS [sed expression on S3.ecf] [sed expression on targets.toml] [sed expression on S4.ecf]: Stage 3-4 variant on C5's Stage 2 files
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace; n=$1; c=$2; V=$W/$n; O=data/inhouse_reductions/LTT9779b
mkdir -p $V/$O/nrs2 || exit 1; cp -r $W/C5/code $V/
for l in records data/published_spectra data/reduction_reference_files $O/uncal; do cp -P $W/C5/$l $V/$l; done
cp $W/C5/$O/orbit.json $V/$O/; ln -s $W/C5/$O/nrs2/Stage2 $V/$O/nrs2/Stage2
sed -i 's/ncpu = 16  /ncpu = 8  /' $V/code/reduction_pipeline/targets.toml
[ -n "$3" ] && sed -i -E "$3" $V/code/reduction_pipeline/templates/nirspec/S3.ecf
[ -n "$4" ] && sed -i -E "$4" $V/code/reduction_pipeline/targets.toml
[ -n "$5" ] && sed -i -E "$5" $V/code/reduction_pipeline/templates/nirspec/S4.ecf
diff -r $W/C5/code $V/code | grep '^[<>]'
bash $W/run.sh $n $c 3 4
