#!/bin/bash
# Rerun step_diag rows 8 and 15 (NaN start in the speed study) at the current code, one core each.
cd /home/imalsky/VULCAN_Project/vulcan-retrieval || exit 1
set -a; source /home/imalsky/VULCAN_Project/.env; set +a
unset PYTHONSAFEPATH
export TMPDIR=/home/imalsky/tmp PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JAX_PLATFORMS=cpu
D=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/bottom100/rerun
git -C /home/imalsky/VULCAN_Project/VULCAN-JAX rev-parse --short HEAD > $D/commits.txt
git -C /home/imalsky/VULCAN_Project/vulcan-forward rev-parse --short HEAD >> $D/commits.txt
git rev-parse --short HEAD >> $D/commits.txt
for r in 8 15; do
  c=$((56 + r % 2))
  taskset -c $c timeout 100m /home/imalsky/VULCAN_Project/.venv/bin/python -u scratch/speed/cold_stages.py \
    --draws scratch/step_diag/draws.npz --rows "$r:$((r + 1))" --out $D > $D/log_$r.txt 2>&1 &
done
wait
echo "EXIT done" >> $D/commits.txt
