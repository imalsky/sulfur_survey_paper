#!/bin/bash
# usage: drive.sh <cpu> <work_dir> <config_json> <obs_npz> <jobs_json> <ids> <out_dir> [--rt-only ID]
# One single-threaded CPU process pinned to one core; runs from <work_dir> (case paths resolve there).
set -u
CPU=$1; WORK=$2; CFG=$3; OBS=$4; JOBS=$5; IDS=$6; OUT=$7; shift 7
HERE=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/mass_fisher
cd "$WORK"
set -a; source /home/imalsky/VULCAN_Project/.env; set +a
unset PYTHONSAFEPATH
export JAX_PLATFORMS=cpu TMPDIR=/home/imalsky/tmp PYTHONUNBUFFERED=1
export JAX_COMPILATION_CACHE_DIR=$HERE/work/jaxcache_cpu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NPROC=1
export XLA_FLAGS="--xla_force_host_platform_device_count=1 --xla_cpu_multi_thread_eigen=false"
echo "start $(date +%s) cpu $CPU ids $IDS"
taskset -c "$CPU" /home/imalsky/VULCAN_Project/.venv/bin/python "$HERE/fd_solve.py" --config "$CFG" --obs "$OBS" \
  --jobs "$JOBS" --ids "$IDS" --out "$OUT" "$@" 2>&1 | grep --line-buffered -v 'Finished \|Compiling \|Persistent compilation\|traced under'
echo "rc=${PIPESTATUS[0]} end $(date +%s)"
