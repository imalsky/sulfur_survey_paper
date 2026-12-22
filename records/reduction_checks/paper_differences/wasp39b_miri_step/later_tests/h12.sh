export OMP_NUM_THREADS=1; taskset -c 60 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s stream.py 1281 1 H12 && touch H12_DONE || touch H12_FAILED
