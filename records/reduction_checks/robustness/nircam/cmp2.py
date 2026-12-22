import pandas as pd, numpy as np
R="/home/imalsky/VULCAN_Project/vulcan-retrieval/data/survey"; D="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions"
a=pd.read_csv(f"{D}/HD189733b_F322W2/spectrum/F322W2_NRCALONG_R100.csv"); b=pd.read_csv(f"{R}/hd189b/F322W2_NRCALONG_R100.csv")
print(a.columns.tolist(), b.columns.tolist())
m=a.merge(b,on="wave_low",suffixes=("_a","_b"))
for c in ["rp/rs_err_low","rp/rs_err_hih"]:
    print(c, (m[c+"_b"]/m[c+"_a"]).describe()[["min","mean","max"]].round(3).tolist())
