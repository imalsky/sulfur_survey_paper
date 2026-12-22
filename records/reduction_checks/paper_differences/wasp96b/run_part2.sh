#!/bin/bash
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/wasp96b
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
taskset -c 22-28 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -I $W/part2_eureka.py nrs1 > $W/part2_nrs1.log.tmp 2>&1 && mv $W/part2_nrs1.log.tmp $W/part2_nrs1.log &
taskset -c 29-35 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -I $W/part2_eureka.py nrs2 > $W/part2_nrs2.log.tmp 2>&1 && mv $W/part2_nrs2.log.tmp $W/part2_nrs2.log &
wait
touch $W/part2.done
