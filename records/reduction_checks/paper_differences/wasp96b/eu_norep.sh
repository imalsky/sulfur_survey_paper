#!/bin/bash
# eu_norep.sh DET CPUS NCPU: Stage 1-2 at production settings again (calints were deleted), then Stage 3 with the
# repairs (control), without them, and without them plus p7thresh=5
set -uo pipefail
DET=$1; C=$2; N=$3
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/wasp96b
cd $W
rm -rf eu/$DET/Stage1_ctrl eu/$DET/Stage2_ctrl
bash run_eu.sh $DET 1 ctrl uncal/ $C $N || exit 1
bash run_eu.sh $DET 2 ctrl $(ls -d eu/$DET/Stage1_ctrl/S1_* | sed "s#^eu/##")/ $C $N || exit 1
S2=$(ls -d eu/$DET/Stage2_ctrl/S2_* | sed "s#^eu/##")/
bash run_eu.sh $DET 3 ctrl2 $S2 $C $N || echo FAILED ctrl2
NOREPAIR=1 bash run_eu.sh $DET 3 norep $S2 $C $N || echo FAILED norep
NOREPAIR=1 bash run_eu.sh $DET 3 norep_p7t5 $S2 $C $N p7thresh=5 || echo FAILED norep_p7t5
echo EU_NOREP_DONE
