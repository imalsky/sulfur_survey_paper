#!/bin/bash
# planets.sh PLANET... : the two-band test of drive.sh on other planets, one after another, 4 processes
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_PYTHON_CLIENT_PREALLOCATE=false CUDA_VISIBLE_DEVICES=0
V=/home/imalsky/VULCAN_Project
cd $V/sulfur_survey_paper/scratch/cs2_wasp107b/full
for p in "$@"; do
  prt="nice -n 5 taskset -c 8-63,72-95 $V/.prt-env/bin/python -W ignore planet.py $p 4"
  [ -f start_$p.json ] || $prt start x | grep chi2 || { echo "PLANET FAILED $p start"; continue; }
  [ -f setup_$p.npz ] || $prt setup setup_$p.npz > /dev/null || { echo "PLANET FAILED $p setup"; continue; }
  bad=0
  for r in 0 1 2 3 4 5; do
    [ -f points_${p}_$r.npy ] || taskset -c 8-63,72-95 $V/.venv/bin/python -W ignore emulate.py $p $r || { bad=1; break; }
    [ -f spectra_${p}_$r.npz ] || $prt points_${p}_$r.npy spectra_${p}_$r.npz | grep spectra_ || { bad=1; break; }
    date "+%H:%M $p round $r ready"
  done
  [ $bad = 1 ] && { echo "PLANET FAILED $p"; continue; }
  taskset -c 8-63,72-95 $V/.venv/bin/python -W ignore emulate.py $p score || echo "PLANET FAILED $p score"
done
echo "PLANETS DONE"
