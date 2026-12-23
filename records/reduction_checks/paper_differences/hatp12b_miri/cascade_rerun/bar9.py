import sys, json
from pathlib import Path
P=Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper"); sys.path.insert(0,str(P/"scratch/h12_map9/tree/code/reduction_pipeline"))
import compare, numpy as np
g=compare.group_bar(P/"scratch/h12_map9/tree/data/inhouse_reductions/HAT-P-12b_MIRI_LRS","mirimage",str(P/"records/reduction_checks/baseline_miri/MIRI_LRS_Heinke_4.95-12.csv"),50,7000,[5.0,10.0])
w,dp,ep,do,eo,r=g.pop("_plot")
for k,v in g.items(): print(k,v if not isinstance(v,float) else round(v,3))
for a in zip(w,dp*1e6,ep*1e6,do*1e6,eo*1e6,r): print(*[round(float(x),3) for x in a])
