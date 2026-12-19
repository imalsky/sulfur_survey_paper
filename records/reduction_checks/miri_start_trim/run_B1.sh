#!/bin/bash
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w107_miri/B1/code/reduction_pipeline
MPLBACKEND=Agg taskset -c 19 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s white_fit.py WASP-107b_MIRI_LRS
echo "EXIT $?" > /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w107_miri/B1/exit_code
