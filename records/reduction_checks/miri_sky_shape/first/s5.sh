set -e; source /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/env.sh; export CORES=58-63
for a in b d; do red $a s5 sci; touch $B/$a/DONE5; echo "== s5 $a done $(date)"; done
