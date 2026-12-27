#!/bin/bash
# run.sh VARIANT CPUS STAGE...: run Eureka! stages of LTT 9779b NRS2 in one variant's folder
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace; v=$1; c=$2; shift 2
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=${CTX:-jwst_1535.pmap} OMP_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
cd $W/$v/code/reduction_pipeline || exit 1
for s in "$@"; do
  a="stage $s"; [ "$s" = 4 ] && a="s4 pub"
  taskset -c $c /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s reduce.py LTT9779b nrs2 $a > $W/$v/log_$s.txt 2>&1 || { echo "stage $s failed"; tail -5 $W/$v/log_$s.txt; exit 1; }
  echo "$(date +%T) $v stage $s done"
done
