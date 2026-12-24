import sys,numpy as np,pandas as pd
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl
w,d,e=fl.reference("NRS2","EurTD"); q=pd.read_csv(sys.argv[1]); b=q[q.ch>=0].pivot_table(index="ch",columns="kind",values="d"); eo=q[q.ch>=0].groupby("ch").e.median().to_numpy()
W=1/e**2; r0=None; ref=b[sys.argv[2]].to_numpy()
off=lambda v:v-(v*W).sum()/W.sum()
for k in sorted(b.columns,key=lambda k:tuple(map(int,k.split("-")))):
    x=b[k].to_numpy(); s=fl.bar_slope(w,x,eo,d,e); y=off(d-x); g=off(x-ref); c=(off(d-ref)*g*W).sum()/(g*g*W).sum() if g.std()>1 else np.nan
    print("%-6s slope %+4.0f +- %2.0f  weighted rms after offset %3.0f | pattern coefficient (1 = published made this way) %+.2f"%(k,s["slope"],s["slope_err_scaled"],((y*y*W).sum()/W.sum())**.5,c))
