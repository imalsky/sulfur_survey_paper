#!/bin/bash
R=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta_run
L=$R/lane_ob.sh
bash $L a 001 006 011 > $R/logs/ob_a.log 2>&1 &
bash $L b 002 007 012 > $R/logs/ob_b.log 2>&1 &
bash $L c 003 008 013 > $R/logs/ob_c.log 2>&1 &
bash $L d 004 009 014 > $R/logs/ob_d.log 2>&1 &
bash $L e 005 010 > $R/logs/ob_e.log 2>&1 &
wait
/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta_oursbkd.py pkl
touch $R/logs/ob.finished
