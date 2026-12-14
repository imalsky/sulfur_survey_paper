set -u
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
export VULCAN_FORWARD_DATA=/home/imalsky/VULCAN_Project/vulcan-retrieval/data
S=scratch/paper_tests/so_recovery
echo "start $(date)"
i=0
for n in hatp26b_all kepler12b_all wasp127b_all wasp39b_all; do
  for r in 1 2; do
    lo=$((8 + 4*i)); hi=$((lo + 3)); i=$((i+1))
    ( taskset -c $lo-$hi /home/imalsky/VULCAN_Project/.venv/bin/python $S/so_contrast.py runs/survey/$n.yaml $S/out_rank1/${n}_r$r.json $r > $S/out_rank1/${n}_r$r.log 2>&1; echo "$n r$r rc=$? $(date +%T)" ) &
  done
done
wait
echo "DONE $(date)"
