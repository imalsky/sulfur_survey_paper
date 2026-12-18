#!/bin/bash
# Eureka! Stage 1 at maximum_cores 1 and 18 (ncpu fixed at 4), jump dumps, then replays at 1/2/12/16/18/32 cores.
set -euo pipefail
# Usage: driver.sh WORK_DIR (outputs, dumps and logs go there; the scripts are read from this folder).
HERE=$(dirname "$(readlink -f "$0")")
PAPER=$(dirname "$(dirname "$(dirname "$HERE")")")
T=${1:?usage: driver.sh WORK_DIR}
mkdir -p "$T/logs"
D=$PAPER/data/inhouse_reductions
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
CPUS=30,31,72,73
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4 MPLBACKEND=Agg
export TMPDIR=/home/imalsky/tmp
cd $T
W166_ECF=$D/WASP-166b/ecf/nrs1/s1/S1_wasp166b_nrs1.ecf
HD_ECF=$D/HD189733b_F322W2/ecf/nrcalong/s1/S1_hd189733b_f322w2_nrcalong.ecf

for mc in 1 18; do
  taskset -c $CPUS $PY $HERE/run_s1.py $W166_ECF $T/w166 wasp166b_nrs1 $mc 4 $T/w166/dump_mc$mc > $T/logs/w166_s1_mc$mc.log 2>&1
done
echo w166_s1 > $T/logs/w166_s1.done
taskset -c $CPUS $PY $HERE/replay.py $T/w166/dump_mc1_jumpdata.pkl 0 8 24 1 2 12 16 18 32 > $T/logs/w166_replay.log 2>&1
taskset -c $CPUS $PY $HERE/replay.py $T/w166/dump_mc1_jumpdata.pkl 76 8 24 1 2 12 16 18 32 > $T/logs/w166_replay76.log 2>&1
echo w166 > $T/logs/w166.done

for mc in 1 18; do
  taskset -c $CPUS $PY $HERE/run_s1.py $HD_ECF $T/hd189 hd189733b_f322w2_nrcalong $mc 4 $T/hd189/dump_mc$mc > $T/logs/hd189_s1_mc$mc.log 2>&1
done
echo hd189_s1 > $T/logs/hd189_s1.done
taskset -c $CPUS $PY $HERE/replay.py $T/hd189/dump_mc1_jumpdata.pkl 0 20 50 1 12 16 18 32 64 > $T/logs/hd189_replay.log 2>&1
taskset -c $CPUS $PY $HERE/replay.py $T/hd189/dump_mc1_jumpdata.pkl 76 20 50 1 12 16 18 32 64 > $T/logs/hd189_replay76.log 2>&1
echo all > $T/logs/ALL.done
