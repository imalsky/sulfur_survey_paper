"""Red bins: conditional best depth against r1, chi2 against r1, and what the record's released model curve itself holds (decoded with its recovered trace series)."""
import numpy as np, exact as X
from scipy.optimize import least_squares
from bootlib import transit
r=np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/blue_bins/recovered_regs.npy"); r=np.where(np.isfinite(r),r,0); t=X.t; ts=t-t[0]; tm=t-t.mean()
def lin(i,f,w,rp,q,r1,g): T=transit(t[g],X.o,q,rp); A=np.array([T,T*tm[g],T*np.exp(-r1*ts[g]),T*r[0][g],T*r[1][g]]).T; c=np.linalg.solve((A*w[:,None]).T@A,(A*w[:,None]).T@f); return A@c,c
GR=(1,3,5,8,12,20,35,60,100)
print("wave published | depth of the best fit to the DATA at fixed r1 =",GR,"| chi2 minus min | decoded from the released MODEL: depth r1 r0(ppm) c1 rms | depth that best fits the DATA with the model's own ramp and slope held")
for i in range(18,28):
    g=np.isfinite(X.F[i])&np.isfinite(X.Mo[i]); md=np.median(X.Mo[i][g]); f=X.F[i][g]/md; m=X.Mo[i][g]/md; w=(md/X.E[i][g])**2; u=X.ld[i]; q=(2*np.sqrt(u[0])*u[1],np.sqrt(u[0])*(1-2*u[1])); rp=np.linspace(.10,.18,161); D=[];C=[]
    for r1 in GR: ch=np.array([(w*(f-lin(i,f,w,a,q,r1,g)[0])**2).sum() for a in rp]); D.append(rp[ch.argmin()]**2*1e6); C.append(ch.min())
    best=None
    for s in (4,10,30,80):
        def fn(p): qq=(2*np.sqrt(p[1])*p[2],np.sqrt(p[1])*(1-2*p[2])); return (lin(i,m,np.ones(len(m)),p[0],qq,p[3],g)[0]-m)*1e6
        z=least_squares(fn,[.14,max(u[0],1e-4),u[1],s],bounds=([.05,1e-6,-.5,.5],[.25,1,1.5,150]),x_scale=[1e-3,1e-2,1e-2,5]); best=z if best is None or z.cost<best.cost else best
    p=best.x; qq=(2*np.sqrt(p[1])*p[2],np.sqrt(p[1])*(1-2*p[2])); mm,c=lin(i,m,np.ones(len(m)),p[0],qq,p[3],g); base=c[0]+c[1]*tm[g]+c[2]*np.exp(-p[3]*ts[g])+c[3]*r[0][g]+c[4]*r[1][g]
    ch=[]; 
    for a in rp: T=transit(t[g],X.o,qq,a)*base; k=(w*T*f).sum()/(w*T*T).sum(); ch.append((w*(f-k*T)**2).sum())
    print(f"{X.w[i]:6.3f} {X.pub[i]:6.0f} |",np.round(D).astype(int),"|",np.round(np.array(C)-min(C),1),f"| {p[0]**2*1e6:6.0f} {p[3]:5.1f} {c[2]/c[0]*1e6:7.0f} {c[1]/c[0]:+.4f} {np.std(mm-m)*1e6:5.1f} | {rp[np.argmin(ch)]**2*1e6:6.0f}; chi2 of released model minus best {(w*(f-m)**2).sum()-min(C):+.1f}",flush=True)
