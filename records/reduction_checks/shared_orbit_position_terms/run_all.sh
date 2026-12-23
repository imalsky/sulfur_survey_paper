#!/bin/bash
D=/home/imalsky/tmp/claude-7011/-home-imalsky-VULCAN-Project/20c05fdd-7ab8-5de7-9745-29dcb471898a/scratchpad/recipe/C_orbit
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
printf '%s\n' HD189733b HD209458b WASP-107b WASP-166b WASP-39b TOI-1130b WASP-80b HAT-P-12b GJ3470b WASP-96b HAT-P-26b WASP-15b HAT-P-30b HAT-P-1b NGTS-2b | taskset -c 28-39 xargs -P 12 -I{} sh -c "/home/imalsky/VULCAN_Project/.eureka-env/bin/python -B -E -s $D/run_planet.py {} $D/out > $D/out/{}.log 2>&1"
echo finished > $D/out/ALL_DONE
