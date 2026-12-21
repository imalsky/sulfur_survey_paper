import pandas as pd, numpy as np
T="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/miri_pass_bar_traces/wasp107b/"
b=pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/miri/base_WASP-107b_MIRI_LRS.csv")
c=pd.read_csv(T+"stage13/mcmc_ctrl.csv"); c2=pd.read_csv(T+"mcmc_control.csv")
print(len(b),len(c),len(c2), c2.columns.tolist()[:12])
for cc in (c,c2):
    d=cc.depth.to_numpy()[:len(b)] if 'depth' in cc else cc.rp.to_numpy()**2
    x=(d-b.d_ours)*1e6; print("trace ctrl minus current prod: mean %.2f rms %.2f max %.2f"%(x.mean(),x.std(),abs(x).max()))
x=(c.depth.to_numpy()-b.d_ours)*1e6
print(np.round(x,1)); print("excluding last 2: rms %.2f"%x[:-2].std())
