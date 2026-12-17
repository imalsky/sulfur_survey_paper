#!/bin/bash
# Dispatch the WASP-39b queue, then the HD 189733b queue, onto free cores; print a short status.
M=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/mass_fisher
R=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/w39_run_check/run_files
H=/home/imalsky/VULCAN_Project/vulcan-retrieval/output/survey_reports/hd189733b_all_nautilus
bash $M/dispatch.sh $M/work/queue_w39_r101815.txt $M/work/jobs_w39_r101815.json $M/out_w39_r101815 $R/observations.npz $M/work w39r
bash $M/dispatch.sh $M/work/queue_w39_lc.txt $M/work/lc_w39.json $M/out_w39_lc $R/observations.npz $M/work w39lc
if [ ! -s $M/work/queue_w39_r101815.txt ] && [ ! -s $M/work/queue_w39_lc.txt ] && [ ! -e $M/work/hold_hd189 ]; then
  bash $M/dispatch.sh $M/work_hd189/queue_hd189_r50924.txt $M/work_hd189/jobs_hd189_r50924.json $M/out_hd189_r50924 $H/observations.npz $M/work_hd189 hd189
fi
echo "w39 jobs done: $(ls $M/out_w39_r101815/job_*.npz 2>/dev/null | wc -l), queue left $(wc -l < $M/work/queue_w39_r101815.txt); hd189 done: $(ls $M/out_hd189_r50924/job_*.npz 2>/dev/null | wc -l), queue left $(wc -l < $M/work_hd189/queue_hd189_r50924.txt)"
grep -h "ok False\|Error\|Traceback\|rc=[1-9]" $M/logs/w39r-*.log $M/logs/hd189-*.log 2>/dev/null | cut -c1-160
