#!/bin/bash
# Stage-1 diagnostics of the two hot columns whose stage 2 was refused, on CPUs 28 and 29.
cd /home/imalsky/VULCAN_Project/vulcan-retrieval || exit 1
unset PYTHONSAFEPATH VULCAN3_SOLVER VULCAN3_CHEM_RHS XLA_FLAGS
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
PY=/home/imalsky/VULCAN_Project/.venv/bin/python
S=scratch/deep_bottom/round2
taskset -c 28 $PY $S/diag_stage1.py w39b 100 700:0 > $S/logs/diag_w39b.log 2>&1 &
taskset -c 29 $PY $S/diag_stage1.py tres4b 100 700:0 > $S/logs/diag_tres4b.log 2>&1 &
wait
echo done > $S/logs/DONE_diag
