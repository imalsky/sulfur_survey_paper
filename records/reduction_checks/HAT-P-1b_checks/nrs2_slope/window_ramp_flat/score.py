"""Score each variant of win.py or win2.py against the published Eureka! NRS2 depths. usage: score.py FILE.csv ..."""
import sys,numpy as np,pandas as pd
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl
w,d,e=fl.reference("NRS2","EurTD"); red=w>4.65; blue=w<=4.65; L=lambda v:v-np.polyval(np.polyfit(w,v,1),w)
for f in sys.argv[1:]:
    q=pd.read_csv(f); wh=q[q.ch<0].set_index(["kind","hw","dy"]).d; b=q[q.ch>=0].pivot_table(index="ch",columns=["kind","hw","dy"],values="d"); eo=q[q.ch>=0].groupby("ch").e.median().to_numpy(); print(f)
    for k in b.columns:
        x=b[k].to_numpy(); s=fl.bar_slope(w,x,eo,d,e); y=d-x; print("  %-22s slope %+4.0f +- %2.0f | step %+4.0f | rms about line: blue %2.0f red %2.0f | white %.0f"%(k,s["slope"],s["slope_err_scaled"],y[red].mean()-y[blue].mean(),L(y)[blue].std(),L(y)[red].std(),wh[k]))
