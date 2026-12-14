#!/bin/bash
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
unset PYTHONSAFEPATH
P=/home/imalsky/VULCAN_Project/.venv/bin/python
D=scratch/start_dependence; O=$D/out
W=$D/case/wasp107b_all.yaml; T=$D/case/toi1130b_all.yaml
run() { taskset -c $1 $P $D/cont.py $2 $3 $4 $5 $O/$6.npz ${7:+--start $7} > $D/logs/$6.log 2>&1; }
run 8  $T $D/cfg/toi1130b_c40k.yaml 14 s2 r2_14_s2_prod $O/p_14_s2.npz &
run 9  $T $D/cfg/toi1130b_c40k.yaml 14 cold r2_14_cold_prod $O/p_14_cold.npz &
run 10 $W $D/cfg/w107b_ff20k.yaml 22 s2 r2_22_s2_ff &
run 11 $W $D/cfg/w107b_ff20k.yaml 22 cold r2_22_cold_ff &
run 12 $W $D/cfg/w107b_ff20k.yaml 22 mid r2_22_mid_ff &
run 13 $T $D/cfg/toi1130b_ff20k.yaml 17 s2 r2_17_s2_ff &
run 14 $T $D/cfg/toi1130b_ff20k.yaml 17 cold r2_17_cold_ff &
run 15 $T $D/cfg/toi1130b_ff20k.yaml 17 mid r2_17_mid_ff &
run 16 $T $D/cfg/toi1130b_ff20k.yaml 14 s2 r2_14_s2_ff $O/p_14_s2.npz &
run 17 $T $D/cfg/toi1130b_ff20k.yaml 14 cold r2_14_cold_ff $O/p_14_cold.npz &
run 18 $T $D/cfg/toi1130b_ff20k.yaml 12 s2 r2_12_s2_ff &
run 19 $T $D/cfg/toi1130b_ff20k.yaml 20 cold r2_20_cold_ff &
wait
touch $D/logs/DONE_R2
