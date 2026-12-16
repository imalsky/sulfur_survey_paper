#!/bin/bash
# The remaining steps in order, each a run_step-style marker: WASP-96b Stage 4 and white fits; the short-chain check
# on CM24 order 2; Feinstein-grid channel fits (short chain); WASP-96b channel fits (short chain).
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/soss_pilot
step() { n=$1; shift; t0=$(date +%s); echo "STEP $n START $(date -Is)"; "$@" > $P/logs/$n.log 2>&1; rc=$?;
         echo "STEP $n END rc=$rc wall_s=$(( $(date +%s) - t0 ))"; [ $rc -eq 0 ] && touch $P/markers/$n.done || touch $P/markers/$n.failed; }
echo "DISK $(du -sm /scratch/imalsky/soss_pilot | cut -f1) MB"
step s4white_w96 /bin/bash $P/run_s4white.sh w96b r26
step s5_w39_cm24short /bin/bash $P/run_s5.sh w39b cm24 1500 500 _short 2
step s5_w39_f23 /bin/bash $P/run_s5.sh w39b f23 1500 500
step s5_w96_r26 /bin/bash $P/run_s5.sh w96b r26 1500 500
echo "DISK $(du -sm /scratch/imalsky/soss_pilot | cut -f1) MB"
