#!/bin/bash
# HAT-P-12b MIRI on TEATRO's own bins, by the survey's recipe: Stage 4, then Stage 5 once the F444W fit has left its cores.
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12_teatro_new/run/code/reduction_pipeline
export MPLBACKEND=Agg OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export CRDS_PATH=/scratch/imalsky/crds_cache
export CRDS_SERVER_URL=https://jwst-crds.stsci.edu
export CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg
export TMPDIR=/home/imalsky/tmp
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
case $1 in
  4) taskset -c 80-83 nice -n 19 $PY reduce.py HAT-P-12b_MIRI_LRS mirimage s4 pub ;;
  5) L=/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/queue/queue.log
     until awk '$0 >= "2026-12-24 06:35:5"' $L | grep -qE "HD189733b_F444W fit (done|FAILED)"; do sleep 20; done
     chrt -i 0 taskset -c 40-63 $PY reduce.py HAT-P-12b_MIRI_LRS s5 pub && touch /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12_teatro_new/fits.done ;;
esac
