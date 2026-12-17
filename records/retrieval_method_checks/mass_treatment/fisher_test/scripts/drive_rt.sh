#!/bin/bash
# usage: drive_rt.sh <cpu> <work_dir> <jobs_json> <ref_id> <out_dir>
# fd_rt.py on one core, single-threaded, from <work_dir> (config at <work_dir>/rundir/config.json).
set -u
CPU=$1; WORK=$2; JOBS=$3; REF=$4; OUT=$5
HERE=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/mass_fisher
cd "$WORK"
set -a; source /home/imalsky/VULCAN_Project/.env; set +a
unset PYTHONSAFEPATH
export JAX_PLATFORMS=cpu TMPDIR=/home/imalsky/tmp PYTHONUNBUFFERED=1
export JAX_COMPILATION_CACHE_DIR=$HERE/work/jaxcache_cpu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NPROC=1
export XLA_FLAGS="--xla_force_host_platform_device_count=1 --xla_cpu_multi_thread_eigen=false"
echo "start $(date +%s) cpu $CPU rt ref $REF"
taskset -c "$CPU" /home/imalsky/VULCAN_Project/.venv/bin/python "$HERE/fd_rt.py" --config "$WORK/rundir/config.json" \
  --jobs "$JOBS" --ref "$REF" --out "$OUT" 2>&1 | grep --line-buffered -v 'Finished \|Compiling \|Persistent compilation\|traced under'
echo "rc=${PIPESTATUS[0]} end $(date +%s)"
