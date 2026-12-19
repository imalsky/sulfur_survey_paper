#!/bin/bash
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/h209_miri/noramp/code/reduction_pipeline
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s white_fit.py HD209458b_MIRI_LRS
echo "EXIT $?" > /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/h209_miri/noramp/exit_code
