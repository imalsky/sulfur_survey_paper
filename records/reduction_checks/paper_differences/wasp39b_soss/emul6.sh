#!/bin/bash
set -uo pipefail
S=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/soss
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1293.pmap TMPDIR=/home/imalsky/tmp
export EMUL_ROOT=$S/emul6 EMUL_CUBES=ctl,ctl_noint,bg_noint,jump_noint,paper,paper_badpix; mkdir -p $EMUL_ROOT
P="taskset -c 50-55 /home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python -E -s $S/emul6.py 50"
for v in ctl:noint paper:badpix bg:noint jump:noint; do $P $v || touch $EMUL_ROOT/${v%%:*}.FAILED; echo "$v finished $(date)"; done
touch $EMUL_ROOT/ALL_DONE
