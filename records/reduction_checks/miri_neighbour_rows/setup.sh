#!/bin/bash
# One frozen tree per mask arm; Stage 3 copied, its STAGE3_COMPLETE mask edited.
set -euo pipefail
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper; W=$P/scratch/miri_rows
for arm in prod only none; do
  A=$W/$arm; mkdir -p $A/data/inhouse_reductions
  git -C $P archive HEAD code | tar -x -C $A
  ln -sfn $P/records $A/records
  for d in published_spectra reduction_reference_files; do ln -sfn $P/data/$d $A/data/$d; done
  for p in HAT-P-12b HD209458b WASP-107b WASP-39b WASP-80b; do
    t=${p}_MIRI_LRS; s=$P/data/inhouse_reductions/$t; d=$A/data/inhouse_reductions/$t
    mkdir -p $d/mirimage $d/logs
    cp -r $s/mirimage/Stage3 $d/mirimage/; cp $s/orbit.json $d/
    python3 - $d $arm <<'PY'
import sys,glob,json
f=glob.glob(sys.argv[1]+"/mirimage/Stage3/*/STAGE3_COMPLETE"); assert len(f)==1
r=json.load(open(f[0])); assert r["masked_columns"]==[192,193,194,351,352,353]
r["masked_columns"]={"prod":r["masked_columns"],"only":[193,352],"none":[]}[sys.argv[2]]
json.dump(r,open(f[0],"w"))
PY
  done
done
