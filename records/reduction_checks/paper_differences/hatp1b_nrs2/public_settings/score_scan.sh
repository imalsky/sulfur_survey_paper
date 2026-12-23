#!/bin/bash
# Residual correlation and white depth against the figure for every scan white curve (r9/white/hp1_scan*_*.h5).
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2
args=""; for f in $H/r9/white/hp1_scan*_*.h5; do n=$(basename $f .h5); args="$args $n=$f"; done
taskset -c 41 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $H/r9/wl_compare.py nrs2 1 40 $args | sed 's/ \[.*//; s/ (paired block bootstrap 1x40)//; s/+- nan ppm//'
