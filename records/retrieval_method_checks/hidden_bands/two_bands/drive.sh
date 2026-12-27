#!/bin/bash
# drive.sh CLOUD PROCESSES : rounds of true spectra and emulator training, then the score. Skips what is already there.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_PYTHON_CLIENT_PREALLOCATE=false CUDA_VISIBLE_DEVICES=0
V=/home/imalsky/VULCAN_Project
cd $V/sulfur_survey_paper/scratch/cs2_wasp107b/full
prt="nice -n 5 taskset -c 8-63,72-95 $V/.prt-env/bin/python -W ignore spectra.py $1 $2"
[ -f setup_$1.npz ] || $prt setup setup_$1.npz > /dev/null || exit 1
for r in 0 1 2 3 4 5; do
  [ -f points_$1_$r.npy ] || taskset -c 8-63,72-95 $V/.venv/bin/python -W ignore emulate.py $1 $r || { echo "DRIVE FAILED $1 round $r"; exit 1; }
  date "+%H:%M round $r points ready"
  [ -f spectra_$1_$r.npz ] || $prt points_$1_$r.npy spectra_$1_$r.npz | grep spectra_ || { echo "DRIVE FAILED $1 spectra $r"; exit 1; }
  date "+%H:%M round $r spectra ready"
done
taskset -c 8-63,72-95 $V/.venv/bin/python -W ignore emulate.py $1 score || { echo "DRIVE FAILED $1 score"; exit 1; }
echo "DRIVE DONE $1"
