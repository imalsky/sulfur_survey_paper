"""Background the Eureka! calints box flux needs so that its transit signal matches the survey's: fit F_none(t) = k F_surv(t) + b_total
(b_total = background summed over the aperture); the subtracted background must be b_total, compared with each estimator.
Regression error bars from the residual scatter (white); the survey flux is the reference."""
import os, sys, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import cmp_depth as C
te,we,se,ee,me,xe=C.load(C.EU); ts,ws,ss,es,ms,xs=C.load(C.SV)
d=np.load(HERE+'/bgvar_flux.npz')
print('band(um)  k(+-)   required bg/pix (+-)  | survey-subtracted 35*D? | estimators per pix: mean, median, stsci_model, far_median')
for lo,hi in ((0.86,1.2),(1.2,1.7),(1.7,2.1),(2.1,2.5),(2.5,2.82),(1.7,2.82),(2.1,2.82)):
    good=(we>=lo)&(we<hi)&np.all(np.isfinite(se),0); goods=(ws>=lo)&(ws<hi)&np.all(np.isfinite(ss),0)&np.all(ms==0,0)
    fs=ss[:,goods].sum(1); fn=d['flux_none'][:,good].sum(1); n=good.sum()
    A=np.column_stack([fs,np.ones_like(fs)]); coef,res,_,_=np.linalg.lstsq(A,fn,rcond=None)
    r=fn-A@coef; s2=r.var(ddof=2); cov=s2*np.linalg.inv(A.T@A)
    k=coef[0]; c=coef[1]   # fn = k fs + c ; c = bg_total the Eureka frame has beyond the survey's... c = +b_req_total (fn includes bg) 
    # required total bg in Eureka frame such that depth matches: bg_req = fn_mean - k*fs_mean = c (since fn = k fs + c)
    ests=[np.mean(d['bg_'+v][:,good])*35*n for v in ('mean','median','stsci_model','far_median')]
    print('%.2f-%.2f  k=%.4f+-%.4f  required bg/pix=%.3f+-%.3f | estimators/pix: %s'%(lo,hi,k,np.sqrt(cov[0,0]),c/(35*n),np.sqrt(cov[1,1])/(35*n),' '.join('%.3f'%(e/(35*n)) for e in ests)))
