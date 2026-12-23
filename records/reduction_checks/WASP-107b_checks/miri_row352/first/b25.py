"""Production Stages 1-2 with the flag of pixel (352,36) cleared: row 352 and the bins with its own measured centre pixel."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from px import *
L=load("WASP-107b"); r,dq,r0=rates("unflag"); p,dp,q0=rates("prod"); w=dict(zip(L["x"].astype(int),L["wave"])); a=slice(330-q0,376-q0); s=np.ones(r.shape[1:],bool); s[352-330,32]=False
print("rates equal elsewhere: share",np.mean((r==p[:,a])[:,s]|(np.isnan(r)&np.isnan(p[:,a]))[:,s]),"flagged share of (352,36) now",(dq[:,22,32]&1).mean())
for m in("optimal","box"):
    f,R=rowflux(r,dq,r0,L,method=m); g,_=rowflux(p[:,a],dp[:,a],330,L,method=m); T=lambda F,rr: fit(L,np.mean([w[k] for k in rr]),sum(F[:,k-330] for k in rr))
    print(m,"row 352 with its centre pixel %.0f+-%.0f, without %.0f+-%.0f;"%(*T(f,[352]),*T(g,[352])),"bin 6.90: 352 out %.0f+-%.0f, in with the pixel %.0f+-%.0f, in without it %.0f+-%.0f;"%(*T(f,[350,351]),*T(f,[350,351,352]),*T(g,[350,351,352])),"survey bin 6.75-7.00: out %.0f+-%.0f, in %.0f+-%.0f"%(*T(f,[349,350,351,353,354]),*T(f,range(349,355))))
