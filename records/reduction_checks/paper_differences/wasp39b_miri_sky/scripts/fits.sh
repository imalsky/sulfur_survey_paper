#!/bin/bash
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/powell_sky; export NT=1
for k in Eur SPA Tib; do $W/scripts/run.sh $W/scripts/fit.py $k > $W/logs/fit_$k.log 2>&1 & done; wait; date > $W/logs/fits.DONE
