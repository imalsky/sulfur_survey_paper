cd /home/imalsky/VULCAN_Project/vulcan-retrieval
unset PYTHONSAFEPATH
export JAX_PLATFORMS=cpu
set -a; . /home/imalsky/VULCAN_Project/.env; set +a
taskset -c 52-55 /home/imalsky/VULCAN_Project/.venv/bin/python scratch/bottom100/one_call_mid.py runs/survey/tres4b_all.yaml hot
echo "EXIT $?"
