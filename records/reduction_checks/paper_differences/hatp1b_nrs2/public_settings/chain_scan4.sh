#!/bin/bash
# Wait for hp1-scan3 (logs/r9_hp1_scan3/all.done), then the remaining leave-one-out variants on hp1_scan.
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2
until [ -e $H/logs/r9_hp1_scan3/all.done ]; do sleep 30; done
exec /bin/bash $H/r9/run_scan.sh hp1_scan 32-36 loo_median_thresh loo_window_len loo_p7thresh
