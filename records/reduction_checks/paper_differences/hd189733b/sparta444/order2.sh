#!/bin/bash
S=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta444
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
set -e
$PY $S/oursbkd444.py pkl > $S/logs/oursbkd_pkl2.log 2>&1
$PY $S/zh_arm.py > $S/logs/zh_arm.log 2>&1
D=$S/work/p2/data.pkl
B="$PY $S/boot444.py"
$B $S/arm_zh.pkl 1000 20 0.2 $S/arm_eu.pkl > $S/logs/boot_zh_vs_eu.log 2>&1 &
$B $S/arm_sparta_coded.pkl 1000 20 0.2 $S/arm_eu.pkl > $S/logs/boot_coded_vs_eu.log 2>&1 &
$B $D 1000 20 0.2 $S/arm_zh.pkl > $S/logs/boot_data_vs_zh.log 2>&1 &
$B $D 1000 20 0.2 $S/arm_sparta_coded.pkl > $S/logs/boot_data_vs_coded.log 2>&1 &
wait
touch $S/logs/order2.finished
