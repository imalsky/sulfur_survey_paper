#!/bin/bash
# one process per CPU 50-60; every run capped at 10 minutes
export OMP_NUM_THREADS=1
C=/scratch/imalsky/miri_method/compare; PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
rm -f $C/logs/all.done
for m in mat exp sho; do for v in WASP-107b WASP-80b WASP-39b HD209458b HAT-P-12b; do echo $v $m; done; done |
 xargs -P 11 -L 1 --process-slot-var=S bash -c 'cd '$C'/code; timeout 600 taskset -c $((50+S)) '$PY' run.py $0 $1 > '$C'/logs/$0_$1.log 2>&1; echo rc $? >> '$C'/logs/$0_$1.log'
date > $C/logs/all.done
