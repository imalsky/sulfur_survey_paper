"""Does a single additive-background error delta (e/s per aperture pixel) describe the depth difference (variant - survey) over 0.86-2.82 um?
model: Delta_depth(lam) = d_survey(lam) * 35 * delta / F_col(lam)  (F_col = survey box flux per column, e/s); compared with a constant offset and a linear trend."""
import os, sys, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import cmp_depth as C
a=np.load(HERE+'/bgvar_depths.npy'); b=np.load(HERE+'/cmp_depth.npy')
lam=a[:,0]; names=['survey','eureka_optspec','mean','median','above_only','below_only','far_median','none','stsci_model']
ts,ws,ss,es,ms,xs=C.load(C.SV)
edges=np.arange(0.86,2.82,0.04)
fcol=[]
for lo,hi in zip(edges[:-1],edges[1:]):
    g=(ws>=lo)&(ws<hi)&np.all(np.isfinite(ss),0)&np.all(ms==0,0); fcol.append(ss[:,g].sum(1).mean()/g.sum())
fcol=np.array(fcol); err=b[:,2]  # Eureka depth error per bin (ppm)
print('F_col (e/s per column) at 0.9,1.5,2.0,2.5 um:',[round(float(np.interp(x,lam,fcol)),0) for x in (0.9,1.5,2.0,2.5)])
w=1/err**2
for i,nm in enumerate(names):
    if nm in ('survey','none'): continue
    y=a[:,1+i]-a[:,1]
    x1=a[:,1]*35/fcol      # ppm per unit delta
    A=[('additive bg delta',x1[:,None]),('constant ppm',np.ones((len(lam),1))),('linear in lambda',np.column_stack([np.ones(len(lam)),lam]))]
    out=[]
    for lab,X in A:
        W=np.sqrt(w)[:,None]; coef=np.linalg.lstsq(X*W,y*W[:,0],rcond=None)[0]; r=(y-X@coef)*W[:,0]
        cov=np.linalg.inv((X*W).T@(X*W)); out.append('%s: coef %s chi2 %.1f/%d'%(lab,np.round(coef,3),np.sum(r**2),len(y)-X.shape[1]))
    print('%-15s'%nm,' | '.join(out))
