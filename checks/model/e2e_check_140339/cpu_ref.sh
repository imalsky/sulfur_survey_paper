set -u
D=/home/imalsky/VULCAN_Project/VULCAN-JAX/scratch/e2e_140339
PY=/home/imalsky/VULCAN_Project/.venv/bin/python
export JAX_PLATFORMS=cpu JAX_ENABLE_X64=1 OMP_NUM_THREADS=1
for c in W39b HD189; do
  mkdir -p $D/cpu_$c; cd $D/cpu_$c
  echo "== $c $(date)"; taskset -c 8-11 $PY -m vulcan3.cli --config $c > cli.log 2>&1; echo "rc=$? $(date)"
done
echo DONE
