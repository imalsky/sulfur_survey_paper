#!/bin/bash
# usage: run_variant.sh DET NAME VARIANT CPUS   (one proc_raw.py run, pinned, writes out/raw/DET_NAME.log and .done)
set -uo pipefail
DET=$1; NAME=$2; VAR=$3; CPUS=$4
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/wasp96b_gap
export TMPDIR=/home/imalsky/tmp OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4 MPLBACKEND=Agg
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
mkdir -p $W/out/raw
taskset -c $CPUS /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $W/proc_raw.py $DET $NAME "$VAR" > $W/out/raw/${DET}_${NAME}.log 2>&1
echo $? > $W/out/raw/${DET}_${NAME}.done
