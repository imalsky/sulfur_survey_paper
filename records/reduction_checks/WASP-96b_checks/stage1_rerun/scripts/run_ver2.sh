#!/bin/bash
# Version test: Stage 1 with Eureka! v1.0, jwst 1.12.2, stcal 1.4.4 and CRDS context jwst_1293.pmap; then our
# driver (jwst 2.0.1, pmap 1535) from Stage 2 on its rateints. usage: run_ver.sh CPUS
set -uo pipefail
T=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1
CPUS=$1
NT=$(taskset -c $CPUS python3 -c "import os; print(len(os.sched_getaffinity(0)))")
export OMP_NUM_THREADS=$NT MKL_NUM_THREADS=$NT OPENBLAS_NUM_THREADS=$NT NUMEXPR_NUM_THREADS=$NT MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
cd $T/v/ver2
echo "== $(date -Is) stage 1 (v1.0)"
CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1293.pmap \
  taskset -c $CPUS /home/imalsky/VULCAN_Project/.eureka-env-jwst1122-v10/bin/python -E -s $T/scripts/s1_v10.py $T/v/ver2/ecf_s1 wasp96b_nrs1 \
  || { echo "FAILED stage 1" > $T/logs/ver2.failed; exit 1; }
bash $T/scripts/run_variant_ctx.sh ver2 $CPUS 2
