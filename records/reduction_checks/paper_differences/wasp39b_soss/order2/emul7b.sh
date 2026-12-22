#!/bin/bash
# after the injections: the stated recipe with the paper's background rectangle (columns 300-500) and the hot-pixel fill, then the two pairs
set -uo pipefail
S=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/soss
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1293.pmap TMPDIR=/home/imalsky/tmp
until [ -e $S/INJ_DONE ]; do systemctl --user is-active -q ov3-inj2.service || [ -e $S/INJ_DONE ] || exit 1; sleep 10; done; sleep 10
export EMUL_ROOT=$S/emul7 EMUL_CUBES=paper,paper_badpix,bg_noint,jump_noint BGX0=300; mkdir -p $EMUL_ROOT
for v in paper:badpix bg:noint jump:noint; do taskset -c 50-55 /home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python -E -s $S/emul7.py 50 $v || touch $EMUL_ROOT/${v%%:*}.FAILED; echo "$v finished $(date)"; done
touch $S/E7_DONE
