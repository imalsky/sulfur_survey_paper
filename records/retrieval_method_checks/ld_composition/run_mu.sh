#!/bin/bash
unset PYTHONSAFEPATH
export OMP_NUM_THREADS=5 OPENBLAS_NUM_THREADS=5 MKL_NUM_THREADS=5 XLA_PYTHON_CLIENT_PREALLOCATE=false CUDA_VISIBLE_DEVICES=0
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
taskset -c 39-43 /home/imalsky/.local/bin/uv run --no-sync --env-file /home/imalsky/VULCAN_Project/.env python scratch/ld_composition/compute_mu.py scratch/wasp15b_overview/run 23040
echo EXIT $?
