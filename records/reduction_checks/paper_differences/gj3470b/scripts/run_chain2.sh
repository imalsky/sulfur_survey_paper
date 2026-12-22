#!/bin/bash
# Relaunch after both units were OOM-killed (f444w at MemoryMax 13G; j1122 uncapped/13G): run sequentially under one cap.
/bin/bash /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/scripts/run_f444w.sh
/bin/bash /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/scripts/run_j1122.sh
echo done > /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/logs/chain2.done
