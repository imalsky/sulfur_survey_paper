import sys, numpy as np
from astropy.io import fits
from exc import hp, clipv
v=sys.argv[1]; R="/scratch/imalsky/crds_cache/references/jwst/nircam/"; C=np.load(f"cube_{v}.npy",mmap_mode='r'); z=np.load(f"d_{v}.npz"); xs=z['x'].astype(int); W=z['W']; ng=C.shape[1]
co0=fits.getdata(R+"jwst_nircam_linearity_0052.fits",'COEFFS').astype(float); A=np.asarray(C)[:,:,:,xs].astype(float); s=hp(z['dep'],41)/np.median(z['dep'])*100
g=np.arange(ng)-(ng-1)/2; ols=g/(g@g); rows=np.arange(26,45); y0=35 if 'HD189' in v else None
if y0 is None: y0=int(np.argmax(np.median(np.median(A[:,-1]-A[:,0],0),1)[5:60])+5)
rows=np.arange(y0-7,y0+8); bg=np.array([r for r in range(5,63) if abs(r-y0)>14])
dq=fits.getdata(R+'jwst_nircam_linearity_0052.fits','DQ')[:64][:,xs]; okp=(dq==0)&np.isfinite(co0[:,:64][:,:,xs]).all(0)&np.isfinite(fits.getdata(R+'jwst_nircam_superbias_0211.fits','SCI')[:,xs])
MK=fits.getdata(R+'jwst_nircam_mask_0076.fits','DQ')[:64][:,xs]; print('mask flagged frac on trace',(MK[rows]&1).mean(), (dq[rows]!=0).mean()); okp&=(MK&1)==0; RN=100.
SBF=fits.getdata(R+"jwst_nircam_superbias_0211.fits",'SCI'); mm=np.median(np.asarray(C[::10]).astype(float),0)-SBF
REF=np.array([[[np.nanmedian(mm[q,:4,a*512+p:(a+1)*512:2]) for p in (0,1)] for a in range(4)] for q in range(ng)])
def refpix(X):
    """subtract the time-mean reference-row level (rows 0-3) per group, amplifier and odd/even column"""
    m=np.nanmedian(np.where(np.isfinite(X),X,np.nan)[::10],0) if False else np.median(X[::10],0)
    for a in range(4):
        for p in (0,1):
            k=(xs//512==a)&(xs%2==p); full=np.arange(a*512+p,(a+1)*512,2); 
            X[...,k]-=REF[:,a,p][None,:,None,None]
    return X
def run(sbn,coef,cmb=ols):
    sb=np.nan_to_num(fits.getdata(R+f"jwst_nircam_superbias_{sbn}.fits",'SCI')[:,xs]) if sbn else 0
    X=refpix(A-sb)
    if coef is not None:
        c=np.nan_to_num(coef[:,:64][:,:,xs]); L=np.zeros_like(X)
        for k in range(6,-1,-1): L=L*X+c[k]
    else: L=X
    F=np.tensordot(cmb,L,axes=(0,1)); F=F-F[:,bg].mean(1,keepdims=True); M=np.median(F,0)[rows]; w=np.where(okp[rows]&(M>0),np.clip(M,0,None)/(np.clip(M,0,None)+RN),0); S=(F[:,rows]*w).sum(1); S/=np.median(S,0); return hp((W*S).sum(0),41)/np.median(z['dep'])*100
med=np.nanmedian(co0[:,4:60,100:1700],(1,2)); flat=np.broadcast_to(med[:,None,None],co0.shape)
T={"raw":(211,None),"flat coef":(211,flat),"ref":(211,co0),"ref sb145":(145,co0),**{f"ref mix {b}":(211,b*co0+(1-b)*flat) for b in (0.5,.8,1.2)}}
print(v,"row",y0,"saved var",np.var(s[clipv(s)]).round(3))
for k,(sbn,c) in T.items():
    for nm,cm in (("ols",ols),("first",np.eye(ng)[1]-np.eye(ng)[0]),("last",np.eye(ng)[-1]-np.eye(ng)[-2])):
        if nm!="ols" and k not in("raw","ref"): continue
        y=run(f"{sbn:04d}",c,cm); q=clipv(y)&clipv(s); print(f"  {k:20s}{nm:6s} var {np.var(y[q]):.3f} corr with saved {np.corrcoef(y[q],s[q])[0,1]:+.3f}  var of difference {np.var((y-s)[q]):.3f}",flush=True)
