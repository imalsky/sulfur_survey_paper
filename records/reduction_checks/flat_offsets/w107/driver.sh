#!/bin/bash
# WASP-107b F444W: Stage 1-2 once (production settings), Stage 3 + Stage 4 pub with bg_hw 15 (production) and 13
# (Welbanks et al. 2024 S3 ecf). Cores 60-67.
set -euo pipefail
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/flat_offsets/w107
T=$W/run/WASP-107b_F444W/nrcalong
PY="taskset -c 60-67 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg NCPU=8
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export TMPDIR=/home/imalsky/tmp
guard() { u=$(quota -s 2>/dev/null | awk '/sda1/{print $2}' | tr -d 'G'); free=$((500 - u)); echo "$(date) free ${free}G"; if [ "$free" -lt 40 ]; then echo "QUOTA GUARD STOP"; touch $W/FAILED; exit 2; fi; }
trap 'touch $W/FAILED' ERR
cd $W/run
guard; $PY $W/run_step.py 1 > $W/logs/s1.log 2>&1
guard; $PY $W/run_step.py 2 > $W/logs/s2.log 2>&1
for bg in 15 13; do
  guard; BG_HW=$bg $PY $W/run_step.py 3 > $W/logs/s3_bg$bg.log 2>&1
  guard; BG_HW=$bg $PY $W/run_step.py s4 > $W/logs/s4_bg$bg.log 2>&1
  mv $T/Stage4_pub $T/Stage4_pub_bg$bg
done
touch $W/DONE
