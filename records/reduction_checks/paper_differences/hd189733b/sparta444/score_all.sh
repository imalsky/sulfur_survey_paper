#!/bin/bash
S=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta444
PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
D=$S/work/p2/data.pkl
$PY $S/score444.py $D sparta 6 > $S/logs/score_sparta.log 2>&1 &
for a in boxT oursbkd eu boxT_nobkd; do $PY $S/score444.py $S/arm_$a.pkl $a 2 > $S/logs/score_$a.log 2>&1 & done
wait
for tau in 0.01 0.02 0.05 0.1 0.2 1.0; do $PY $S/boot444.py $D 1000 20 $tau > $S/logs/boot_sparta_tau$tau.log 2>&1 & done
wait
B="$PY $S/boot444.py"
$B $S/arm_boxT.pkl 1000 20 0.2 $D > $S/logs/boot_boxT_vs_data.log 2>&1 &
$B $S/arm_opt_noclean.pkl 1000 20 0.2 $D > $S/logs/boot_noclean_vs_data.log 2>&1 &
$B $S/arm_boxT.pkl 1000 20 0.2 $S/arm_oursbkd.pkl > $S/logs/boot_boxT_vs_oursbkd.log 2>&1 &
$B $S/arm_oursbkd.pkl 1000 20 0.2 $S/arm_eu.pkl > $S/logs/boot_oursbkd_vs_eu.log 2>&1 &
$B $S/arm_eu.pkl 1000 20 0.2 > $S/logs/boot_eu_vs_prod.log 2>&1 &
$B $S/arm_boxT.pkl 1000 20 0.2 $S/arm_boxT_nobkd.pkl > $S/logs/boot_boxT_vs_nobkd.log 2>&1 &
$B $S/arm_oursbkd.pkl 1000 20 0.2 > $S/logs/boot_oursbkd_vs_prod.log 2>&1 &
$B $S/arm_boxT.pkl 1000 20 0.2 > $S/logs/boot_boxT_vs_prod.log 2>&1 &
wait
touch $S/logs/score_all.finished
