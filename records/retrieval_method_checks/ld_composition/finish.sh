#!/bin/bash
set -e
unset PYTHONSAFEPATH
export OMP_NUM_THREADS=5 OPENBLAS_NUM_THREADS=5 MKL_NUM_THREADS=5 XLA_PYTHON_CLIENT_PREALLOCATE=false CUDA_VISIBLE_DEVICES=0
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
L=scratch/ld_composition; RUN=scratch/wasp15b_overview/run
free=$(quota -w | awk 'END{print int(($3-$2)/1048576)}'); echo "free GB $free"; [ "$free" -ge 20 ] || { echo "LOW DISK"; exit 2; }
U="taskset -c 39-43 /home/imalsky/.local/bin/uv run --no-sync --env-file /home/imalsky/VULCAN_Project/.env python"
$U $L/compute_mu.py $RUN 23040; echo MU_DONE
$U $L/compute_jr.py $RUN $L/mu_cache_23040.npz 3000 1e-3; echo JR_DONE
ls -t $L/*jr*.npz | head -1
$U $L/reweight.py $RUN $L/mu_cache_23040.npz $(ls -t $L/*jr*.npz | head -1) > $L/result_full.txt; echo RW_DONE
touch $L/finish.done
