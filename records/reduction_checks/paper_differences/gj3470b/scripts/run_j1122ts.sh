#!/bin/bash
export CRDS_PATH=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/crds1093 CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1093.pmap
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 TMPDIR=/home/imalsky/tmp
for s in $(seq 1 9); do
  [ -f /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/logs/j1122_ref_seg$(printf %03d $s).npz ] && continue
  taskset -c 46-49 /home/imalsky/VULCAN_Project/.eureka-env-jwst1122/bin/python -E -s /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/scripts/j1122_refts.py $s 2>&1 | grep "^seg \|Error\|Traceback" || true
  [ -f /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/logs/j1122_ref_seg$(printf %03d $s).npz ] || { echo "seg $s failed" > /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/logs/j1122ts.fail; exit 1; }
done
echo done > /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/logs/j1122ts.done
