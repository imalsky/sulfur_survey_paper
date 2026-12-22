"""exact.py again with (a) the trace series recovered from the record's own model curves, (b) their LD fixed at the stated centres, (c) r1 grid opened below 5 per day."""
import numpy as np, exact as X
from multiprocessing import Pool
r=np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/blue_bins/recovered_regs.npy"); r=np.where(np.isfinite(r),r,0)
A=np.c_[np.ones(r.shape[1]),r.T]; 
for n,q in (("ypos",X.y),("ywidth",X.s)): c=np.linalg.lstsq(A,q,rcond=None)[0]; print("our",n,"explained by the recovered pair: R2 %.3f"%(1-((q-A@c)**2).sum()/((q-q.mean())**2).sum()))
y0,s0,R0=X.y,X.s,X.R1
def go(lab,free=True,pairs=range(28)):
    with Pool(4) as p: q=np.array(sorted(p.map(X.one,[(i,True,free) for i in range(28)],chunksize=1)))
    w=X.w
    for nm,m in (("5-10",w<10),(">10",w>10)):
        z=q[m,1]-X.pub[m]; print(f"{lab:>46} {nm:>5}: median-pub mean {z.mean():+7.1f}, sd/sqrt(n) {z.std(ddof=1)/m.sum()**.5:4.0f}; mode-pub {(q[m,4]-X.pub[m]).mean():+7.1f}; half width/pub error {np.median((q[m,3]-q[m,2])/2/X.epub[m]):.2f}",flush=True)
    print("      >10 um bins, median-pub:",np.round(q[w>10,1]-X.pub[w>10]).astype(int),"r1 median",q[w>10,5],flush=True)
go("ours: LD fixed",False)
X.y,X.s=r[0],r[1]; go("recovered series, free LD"); go("recovered series, LD fixed",False)
X.R1=np.r_[np.arange(.5,5,.5),R0]; X.WR=np.gradient(X.R1); go("recovered series, LD fixed, r1 from 0.5",False)
