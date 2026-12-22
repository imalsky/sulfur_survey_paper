export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; PY="taskset -c 59 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
$PY stream.py 1177 1 W80 && $PY stream.py 1281 1 H12 && touch ST_DONE || touch ST_FAILED
