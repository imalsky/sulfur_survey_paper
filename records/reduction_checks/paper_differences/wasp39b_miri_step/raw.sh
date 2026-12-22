export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39step; PY="taskset -c 60 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
$PY rawcube.py WASP-39b_MIRI_LRS cube_w39.npz && $PY rawcube.py WASP-107b_MIRI_LRS cube_w107.npz 2 && $PY rawcube.py HD209458b_MIRI_LRS cube_h209.npz 2 && touch RAW_DONE || touch RAW_FAILED
