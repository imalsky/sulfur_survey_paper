#!/bin/bash
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/home/imalsky/tmp
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
unset PYTHONSAFEPATH
P=/home/imalsky/VULCAN_Project/.venv/bin/python
D=scratch/start_dependence
W=$D/case/wasp107b_all.yaml; T=$D/case/toi1130b_all.yaml
run() { taskset -c $1 $P $D/cont.py $2 $3 $4 $5 $D/out/$6.npz > $D/logs/$6.log 2>&1; }
run 8 $W $D/case/w107b/W107b_survey_cap10k.yaml 22 coldcheck p_22_coldcheck &
run 9 $W $D/cfg/w107b_c20k.yaml 22 s2 p_22_s2 &
run 10 $W $D/cfg/w107b_c20k.yaml 22 cold p_22_cold &
run 11 $T $D/cfg/toi1130b_c20k.yaml 14 s2 p_14_s2 &
run 12 $T $D/cfg/toi1130b_c20k.yaml 14 cold p_14_cold &
run 13 $T $D/cfg/toi1130b_c20k.yaml 17 s2 p_17_s2 &
run 14 $T $D/cfg/toi1130b_c20k.yaml 17 cold p_17_cold &
run 15 $T $D/cfg/toi1130b_c20k.yaml 20 s2 p_20_s2 &
run 16 $T $D/cfg/toi1130b_c20k.yaml 20 cold p_20_cold &
run 17 $T $D/cfg/toi1130b_c20k.yaml 12 s2 p_12_s2 &
run 18 $T $D/cfg/toi1130b_c20k.yaml 12 cold p_12_cold &
run 19 $W $D/cfg/w107b_c20k.yaml 22 mid p_22_mid &
wait
touch $D/logs/DONE_PILOT
