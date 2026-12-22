#!/bin/bash
set -uo pipefail
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
D=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nirspec_slopes/logs
for i in $(seq 1 120); do
  [ -e $D/w107_s4.done ] && break
  [ "$(systemctl --user is-active nirslope-w107)" != "active" ] && break
  sleep 30
done
P="taskset -c 61-64 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nirspec_slopes/hp1_s4.py"
$P s3 theirs_norep noflat && date > $D/hp1_s3_theirs_norep.done
$P s3 theirs_bghw4 noflat && date > $D/hp1_s3_theirs_bghw4.done
$P s3 theirs flat && date > $D/hp1_s3_theirs_flat.done
