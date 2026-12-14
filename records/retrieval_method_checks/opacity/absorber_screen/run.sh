#!/bin/bash
# The leave-one-out absorber screen for each sulfur-survey planet: the nominal state and four prior draws each.
D=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/absorber_screen
cd /home/imalsky/VULCAN_Project/vulcan-retrieval || exit 1
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
unset PYTHONSAFEPATH
export JAX_PLATFORMS=cpu TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
git rev-parse HEAD > "$D/commit"; git status --short > "$D/status"; date > "$D/started"
cores=(32 33 34 35 36 38)
i=0; pids=()
for p in wasp39b wasp107b wasp96b wasp166b hd189733b hd209458b; do
  taskset -c "${cores[$i]}" /home/imalsky/VULCAN_Project/.venv/bin/python validation/opacity_leave_one_out.py \
    --spec "runs/survey/$p.yaml" --states 4 --seed 0 > "$D/$p.log" 2>&1 &
  pids+=($!); i=$((i+1))
done
fail=0
for p in "${pids[@]}"; do wait "$p" || fail=$((fail+1)); done
date > "$D/done"; echo "screens that did not pass or did not finish: $fail" >> "$D/done"
