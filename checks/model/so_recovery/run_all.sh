set -u
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
export VULCAN_FORWARD_DATA=/home/imalsky/VULCAN_Project/vulcan-retrieval/data
S=scratch/paper_tests/so_recovery
echo "start $(date)"
i=0
for spec in runs/survey/*_all.yaml; do
  n=$(basename $spec .yaml); lo=$((8 + 3*i)); hi=$((lo + 2)); i=$((i+1))
  ( taskset -c $lo-$hi /home/imalsky/VULCAN_Project/.venv/bin/python $S/so_contrast.py $spec $S/out/$n.json > $S/out/$n.log 2>&1; echo "$n rc=$? $(date +%T)" ) &
done
wait
echo "DONE $(date)"
