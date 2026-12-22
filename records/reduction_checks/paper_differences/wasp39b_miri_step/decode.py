"""Read rp, LD, r0, r1 and the trace terms out of the record's released model curves (noiseless), 28 channels."""
import numpy as np, exact as X
from scipy.optimize import least_squares
from bootlib import transit
t=X.t; ts=t-t[0]; tm=t-t.mean(); y=np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/blue_bins/recovered_regs.npy") if False else None
print(" wave published  depth(model) u1K u2K (prior centre)  r0*1e6 r1  ypos  ywidth  c1  rms ppm of the decode")
R=[]
for i in range(28):
    m=X.Mo[i]; g=np.isfinite(m); f=m[g]/np.median(m[g]); best=None
    def parts(p):
        rp,u1,u2,r1=p; q=2*np.sqrt(abs(u1))*u2,np.sqrt(abs(u1))*(1-2*u2); T=transit(t[g],X.o,q,rp); A=np.array([T,T*tm[g],T*np.exp(-r1*ts[g]),T*X.y[g],T*X.s[g]]).T; c=np.linalg.lstsq(A,f,rcond=None)[0]; return A@c-f,c
    for r1 in (6,12,25,50,90):
        r=least_squares(lambda p:parts(p)[0]*1e6,[.143,X.ld[i,0],X.ld[i,1],r1],bounds=([.05,1e-5,-.5,3],[.25,1,1.5,130]),x_scale=[1e-3,1e-2,1e-2,5])
        if best is None or r.cost<best.cost: best=r
    e,c=parts(best.x); rp,u1,u2,r1=best.x; R.append((rp,u1,u2,r1,*c)); print(f"{X.w[i]:6.3f} {X.pub[i]:7.0f} {rp**2*1e6:9.0f}  {u1:.4f} {u2:.3f} ({X.ld[i,0]:.4f} {X.ld[i,1]:.3f}) {c[2]/c[0]*1e6:8.0f} {r1:5.1f} {c[3]/c[0]:+.5f} {c[4]/c[0]:+.5f} {c[1]/c[0]:+.5f} {e.std()*1e6:6.1f}")
np.save("decoded.npy",np.array(R))
