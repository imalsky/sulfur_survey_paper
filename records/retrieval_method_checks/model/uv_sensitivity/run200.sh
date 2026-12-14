set -u
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
export VULCAN_FORWARD_DATA=/home/imalsky/VULCAN_Project/vulcan-retrieval/data
S=scratch/paper_tests/uv_sensitivity
RUN=output/survey_reports/hd189733b_all_nautilus
PY=/home/imalsky/VULCAN_Project/.venv/bin/python
echo "start $(date)"
for k in $(seq 0 37); do
  lo=$((48 + 4*k)); hi=$((lo+4)); c=$((20 + k))
  ( taskset -c $c $PY $S/uv_resolve.py $S/hd189733b_moses.yaml $RUN 200 $lo:$hi $S/out/moses200_$k.npz > $S/out/moses200_$k.log 2>&1; echo "moses200 $k rc=$? $(date +%T)" ) &
done
wait
echo "DONE $(date)"
