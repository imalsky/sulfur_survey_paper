#!/bin/bash
# eu_s1var.sh DET CPUS NCPU NAME KEY=VALUE: Eureka! Stage 1 variant, then Stage 2 and Stage 3 at production settings
set -uo pipefail
DET=$1; C=$2; N=$3; NAME=$4; KV=$5
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/wasp96b
cd $W
bash run_eu.sh $DET 1 $NAME uncal/ $C $N $KV || exit 1
bash run_eu.sh $DET 2 $NAME $(ls -d eu/$DET/Stage1_$NAME/S1_* | sed "s#^eu/##")/ $C $N || exit 1
bash run_eu.sh $DET 3 $NAME $(ls -d eu/$DET/Stage2_$NAME/S2_* | sed "s#^eu/##")/ $C $N || exit 1
rm -f eu/$DET/Stage1_$NAME/S1_*/*_rateints.fits eu/$DET/Stage1_$NAME/S1_*/*_rate.fits
echo EU_S1VAR_DONE
