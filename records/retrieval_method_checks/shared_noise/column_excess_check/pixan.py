"""Rows and groups tests from own binned raw groups. usage: pixan.py VISIT"""
import sys, numpy as np
HW=int(sys.argv[2])
from astropy.io import fits
from exc import hp, clipv
from cc import ml
v=sys.argv[1]; R="/scratch/imalsky/crds_cache/references/jwst/nircam/"; win=41; gain=.9452
C=np.load(f"cube_{v}.npy",mmap_mode='r'); z=np.load(f"d_{v}.npz"); xs=z['x'].astype(int); W=z['W']; T=z['T']; nt,ng=C.shape[:2]; npar=4 if 'HD189' in v else 3
sb=fits.getdata(R+"jwst_nircam_superbias_0211.fits",'SCI')[:,xs]; co=fits.getdata(R+"jwst_nircam_linearity_0052.fits",'COEFFS')[:,:64,:][:,:,xs]
sat=fits.getdata(R+"jwst_nircam_saturation_0097.fits",'SCI')[:64][:,xs]; dq=fits.getdata(R+"jwst_nircam_linearity_0052.fits",'DQ')[:64][:,xs]
badp=np.logical_not(np.isfinite(sb)&np.isfinite(co).all(0)); sb=np.where(badp,0,sb); co=np.where(badp,0,co); X=np.asarray(C[:,:,:,:])[:,:,:,xs].astype(np.float64)-sb        # t,g,row,col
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
X=refpix(X)
lin=np.zeros_like(X)
for k in range(co.shape[0]-1,-1,-1): lin=lin*X+co[k]
med=np.median(lin[:,-1]-lin[:,0],0); print('bad',badp.mean(), 'finite',np.isfinite(X).mean()); prof=np.nan_to_num(np.median(med,1)); print(np.round(prof).astype(int)); y0=int(np.argmax(prof[4:60])+4); rows=np.arange(y0-9,y0+10); bg=np.array([r for r in range(5,63) if abs(r-y0)>14])
print(v,"groups",ng,"trace row",y0,"row profile /peak",np.round(prof[rows]/prof[y0],3)); lv=np.median(X[:,:, y0],axis=(0,2)); print("peak-row raw signal by group [DN]",np.round(lv),"saturation",np.median(sat[y0]),"max pixel last group",np.percentile(np.median(X[:,-1],0),99.9).round())
def bgsub(A):
    B=A[...,bg,:]; m=np.median(B,axis=(0,1)); g=(abs(m-np.median(m,0))<60)&np.logical_not(badp[bg]); return A-(np.where(g,B,0).sum(-2,keepdims=True)/g.sum(0))
L={'lin':bgsub(lin),'raw':bgsub(X)}
g=np.arange(ng)-(ng-1)/2; ols=g/(g@g)
CMB={'ols':ols,'first':np.eye(ng)[1]-np.eye(ng)[0],'last':np.eye(ng)[-1]-np.eye(ng)[-2]}
def lc(kind,cmb): return np.tensordot(CMB[cmb],L[kind],axes=(0,1))[:,rows]      # t,row,col
base=lc('lin','ols'); M=np.median(base,0); dn=((base-M/1.)[1:]-(base-M)[:-1]); vv=(np.median(abs(dn),0)*1.4826)**2/2
ok=np.logical_not(badp[rows])&(M>0.005*M.max(0))&(dq[rows]==0)&np.isfinite(vv)
BOX=(abs(rows-y0)<=HW)[:,None]
def setlc(F,mask):
    w=np.where(mask&ok&BOX,1.0,0); w=w/np.maximum((w*M).sum(0),1e-9); return (F*w).sum(1)
P=W; r0=np.median(z['dep'])
def depth(S):   # S t,col ; returns fractional depth hp [ppm of depth], noise residuals hp
    m=S[T<T[0]+.02].mean(0) if False else np.median(S,0); S=S/m
    y=(P*S).sum(0); 
    # residuals: remove fitted transit by regression on P-space: use the saved design through white transit
    return y,S
from ext import par, transit
e,_=par(v); 
import h5py,glob
from ext import D
Lc=h5py.File(glob.glob(D+v+"/nrcalong/Stage4_sci/*/ap*/*LCData.h5")[0]); ld=[np.median(Lc['exotic-ld_quad'][:,q]) for q in (0,1)]
exp=int(z['n'])*np.median(np.diff(T))/int(z['n']); a=transit(T,e,e['rp'],ld,exp); b=transit(T,e,e['rp']*1.01,ld,exp); Ad=np.stack([a,(b-a)/(e['rp']**2*(1.01**2-1)),a*(T-T.mean())]+([a*np.exp(-e['r1']*(T-T[0]))] if 'r1' in e else []),1); Pm=np.linalg.pinv(Ad)
def an(S):
    c=Pm@S; y=e['rp']**2+c[1]/c[0]; r=(S-Ad@c)/c[0]; r=np.clip(r,-5*r.std(0),5*r.std(0)); return hp(y,win)/r0*100,hp(r.T,win)*np.sqrt((Pm[1]**2).sum())/r0*100   # percent of depth
def exc(A,B,lab):
    (ya,ra),(yb,rb)=A,B; g=clipv(ya)&clipv(yb); f=nt/(nt-npar)/nt; na,nb,nab=(ra**2).sum(1)*f,(rb**2).sum(1)*f,(ra*rb).sum(1)*f
    from scipy.ndimage import median_filter as mf
    g&=(na<2.5*mf(na,61))&(nb<2.5*mf(nb,61))
    V=[(p-q)[g].mean()/gain for p,q in ((ya*ya,na),(yb*yb,nb),(ya*yb,nab))]; E=[(p-q)[g].std()/g.sum()**.5/gain for p,q in ((ya*ya,na),(yb*yb,nb),(ya*yb,nab))]
    w=1/((na+.15)*(nb+.15)); cw=((w*(ya*yb-nab))[g].sum()/w[g].sum())/gain; ew=np.sqrt((w[g]**2*((ya*yb-nab)[g]-cw)**2).sum())/w[g].sum()/gain
    print(f"{lab:44s} n {g.sum()} noise {na[g].mean()**.5:.2f} {nb[g].mean()**.5:.2f} %; excess var A {V[0]:.3f}+-{E[0]:.3f} B {V[1]:.3f}+-{E[1]:.3f} cov {V[2]:+.3f}+-{E[2]:.3f} (weighted {cw:+.3f}+-{ew:.3f}) %^2 ; corr {V[2]/np.sqrt(max(V[0],1e-9)*max(V[1],1e-9)):+.2f}",flush=True); return V
full=an(setlc(base,np.ones_like(ok))); saved=hp(z['dep'],win)/r0*100; k=clipv(saved)&clipv(full[0]); print("resid sd per bin my %.4f%% saved %.4f%%"%(np.median((full[1]**2).mean(1)**.5/np.sqrt((Pm[1]**2).sum()))*r0,np.median(hp(z["res"].T.astype(float),win).std(1))*100)); print("corr of my raw-group depths with the Stage 3 depths",np.corrcoef(full[0][k],saved[k])[0,1])
exc(full,full,"full aperture, own extraction")
ev=((rows%2)==0)[:,None]&np.ones_like(ok); up=(rows>y0)[:,None]&np.ones_like(ok)
# lower/upper split balancing: rows <= y0-1 against >= y0
o=np.argsort(-np.median(M,1)); core=np.isin(np.arange(len(rows)),o[:2])[:,None]&np.ones_like(ok)
for lab,m in (("even | odd rows",ev),("rows > peak | rows <= peak",up),("two brightest rows | the rest",core)):
    exc(an(setlc(base,m)),an(setlc(base,np.logical_not(m))),lab)
for kind in ('lin','raw'):
    f1,l1=(an(setlc(lc(kind,q),np.ones_like(ok))) for q in ('first','last')); exc(f1,l1,f"{kind}: first difference | last difference")
    for q in ('first','last'):
        F=lc(kind,q); exc(an(setlc(F,ev)),an(setlc(F,np.logical_not(ev))),f"   {kind} {q}: even | odd")
r=an(setlc(lc('raw','ols'),np.ones_like(ok))); exc(full,r,"linearised | raw, all groups")
# per-pixel depths for later
Y=np.array([an(base[:,i])[0] for i in range(len(rows))]); N=np.array([ (an(base[:,i])[1]**2).mean(1) for i in range(len(rows))])
np.savez(f"pp_{v}.npz",Y=Y,N=N,M=M,rows=rows,x=xs,ok=ok,lev=np.median(X[:,-1],0)[rows],lev0=np.median(X[:,0],0)[rows],full=full[0],nf=(full[1]**2).mean(1),co=co[:,rows],ols=np.array([np.median(L['lin'][:,k],0)[rows] for k in range(ng)]))
