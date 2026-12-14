set -u
cd /home/imalsky/VULCAN_Project/vulcan-retrieval
export VULCAN_FORWARD_DATA=/home/imalsky/VULCAN_Project/vulcan-retrieval/data
S=scratch/paper_tests/uv_sensitivity
RUN=output/survey_reports/hd189733b_all_nautilus
PY=/home/imalsky/VULCAN_Project/.venv/bin/python
echo "start $(date)"
for k in $(seq 0 23); do
  lo=$((2*k)); hi=$((lo+2)); c=$((40 + k))
  ( taskset -c $c $PY $S/uv_resolve.py $S/hd189733b_moses.yaml $RUN 48 $lo:$hi $S/out/moses_$k.npz > $S/out/moses_$k.log 2>&1; echo "moses $k rc=$? $(date +%T)" ) &
done
for k in 0 1 2 3; do
  lo=$((2*k)); hi=$((lo+2)); c=$((64 + k))
  ( taskset -c $c $PY $S/uv_resolve.py runs/survey/hd189733b_all.yaml $RUN 48 $lo:$hi $S/out/proxy_$k.npz > $S/out/proxy_$k.log 2>&1; echo "proxy $k rc=$? $(date +%T)" ) &
done
wait
echo "DONE $(date)"
