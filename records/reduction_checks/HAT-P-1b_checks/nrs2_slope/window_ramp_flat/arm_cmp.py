"""Does using fewer readings of the ramp make the published Eureka! NRS2 shape? Each arm less the full ramp, against published less full ramp."""
import sys,numpy as np,pandas as pd
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl
w,d,e=fl.reference("NRS2","EurTD"); H=__file__.rsplit("/",1)[0]
q={a:pd.read_csv(f"{H}/arm_{a}.csv").query("ch>=0").sort_values("ch") for a in ("all","first16","first13","early","late","nofirst","nolast")}
D={a:v.d.to_numpy() for a,v in q.items()}; E={a:v.e.to_numpy() for a,v in q.items()}; y=d-D["all"]
def line(v,s):
    A=np.column_stack([np.ones(len(w)),w-w.mean()])/s[:,None]; C=np.linalg.inv(A.T@A); p=C@A.T@(v/s); r=(v-A@p*s)/s; f=max(1,(r@r/(len(w)-2))**.5); return p[1],f*C[1,1]**.5
print("published less ours (all 19 readings): slope %+.0f +- %.0f ppm/um"%line(y,np.full(len(w),np.std(y))))
for a in list(D)[1:]:
    x=D[a]-D["all"]; s=np.sqrt(np.maximum(E[a]**2-E["all"]**2,1)); sl,se=line(x,s)
    X=np.column_stack([np.ones(len(w)),x]); p,*_=np.linalg.lstsq(X,y,rcond=None); r=y-X@p; se2=(r@r/(len(w)-2)*np.linalg.inv(X.T@X)[1,1])**.5
    print(f"{a:8s} less all: slope {sl:+4.0f} +- {se:3.0f} | published pattern on it: {p[1]:+.2f} +- {se2:.2f}, corr {np.corrcoef(x,y)[0,1]:+.2f}, corr after a line {np.corrcoef(x-np.polyval(np.polyfit(w,x,1),w),y-np.polyval(np.polyfit(w,y,1),w))[0,1]:+.2f}; scatter of the change {x.std():.0f}")
