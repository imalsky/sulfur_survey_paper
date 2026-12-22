#!/bin/bash
# six processes, one thread each
cd /home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/covariance || exit 1
export OMP_NUM_THREADS=1
mkdir -p sims4
for k in drift30 drift60 block15 drift15 drift120 phase block30; do for g in F322W2 F444W; do echo "$g $k"; done; done |
  taskset -c 50-55 xargs -P 6 -L 1 bash -c '/home/imalsky/VULCAN_Project/.eureka-env/bin/python coverage.py $0 $1 500 sims4/$0_$1.npz' > sims4/run.log 2>&1
echo ALLDONE >> sims4/run.log
