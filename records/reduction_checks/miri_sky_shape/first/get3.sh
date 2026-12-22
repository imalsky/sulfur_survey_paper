B=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg; PY="taskset -c 63 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s -W ignore"
$PY $B/calget.py 2783 1 W39 && $PY $B/calget.py 1280 1 W107 && $PY $B/calget.py 1177 1 W80; touch $B/GET_DONE
