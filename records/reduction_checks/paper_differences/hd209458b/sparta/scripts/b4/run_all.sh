#!/bin/bash
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hd209_errors
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
seq 3920 40 4880 | xargs -P 8 -I{} /bin/bash $H/b4/one.sh {}
touch $H/b4/all.done
