#!/bin/bash
# go.sh FIRST_CPU NPROC: the four fits side by side, NPROC processes each, from FIRST_CPU up, at the lowest priority.
# A stopped fit goes on from its file; the batch is fixed at 96 points, so the number of processes does not change the fit.
set -eu
D=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/retrieval_method_checks/gj3470b_so2_binning
export PYTHONPATH=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks/second/site OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
c=$1; n=$2; pids=()
for a in "1" "1 SO2" "2" "2 SO2"; do
  read -r w gas <<<"$a"; f="width${w}${gas:+_no_SO2}"
  [ -f "$D/${f}_fit.npz" ] && continue
  nice -n 19 taskset -c $c-$((c+n-1)) /home/imalsky/VULCAN_Project/.prt-env/bin/python -W ignore $D/fit.py $w $n $gas > "$D/$f.txt" 2>&1 &
  pids+=($!); c=$((c+n))
done
rc=0; for p in "${pids[@]}"; do wait "$p" || rc=1; done
echo "all fits ended, rc $rc"; exit $rc
