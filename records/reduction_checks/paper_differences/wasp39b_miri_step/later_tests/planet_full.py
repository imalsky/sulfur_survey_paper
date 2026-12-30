"""Depths past 10 um against Powell's models and against the planet's lowest depth elsewhere; break scan of (depth - model). Depths: our Stage 3 light curves (box) and raw-ramp 'flat' fit are used through a common linear fit."""
import sys; sys.path[:0]=["/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight","/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/mismatch_trace/item1"]
import numpy as np,h5py,glob
from mirilib import transit
from lcfit5 import s3file,orbit
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/"; Z="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo/"
rd=lambda f:np.array([[float(v) for v in l.split()] for l in open(f) if l[:1].isdigit()])
A=rd(Z+"ExtendedFigure3_PICASO_Grid/models_with_SO2_Fig_ED3a.txt"); B=rd(Z+"ExtendedFigure3_PICASO_Grid/models_without_SO2_Fig_ED3b.txt"); A=A[np.argsort(A[:,0])]; B=B[np.argsort(B[:,0])]
bn=lambda x,y,a,b:float(np.mean(y[(x>=a)&(x<b)])*1e4)
print("model depths ppm in 5-6,6-7,7-8,8-9,9-10,10-10.5,10.5-11,11-12"); E=[(5,6),(6,7),(7,8),(8,9),(9,10),(10,10.5),(10.5,11),(11,12)]
print([l.strip()[:120] for l in open(Z+"ExtendedFigure3_PICASO_Grid/models_with_SO2_Fig_ED3a.txt") if l[:1]=='"'])
for n,M in (("with",A),("without",B)):
    for j in range(1,M.shape[1]): print(n,"col",j,[round(bn(M[:,0],M[:,j],*e)) for e in E])
with h5py.File(s3file("W39"),"r") as f: w=f["wave_1d"][:].astype(float); t=f["time"][:].astype(float); s=f["optspec"][:].astype(float); m=f["optmask"][:].astype(bool); sb=f["stdspec"][:].astype(float)
s[m]=np.nan; o=orbit("W39"); k=(t-t[0])*86400>=100; t=t[k]; n=len(t); rng=np.random.default_rng(7); L=20; IDX=[np.concatenate([np.arange(a,a+L) for a in rng.integers(0,n-L+1,n//L+1)])[:n] for _ in range(4000)]
e=np.arange(5.0,11.76,.25); T=transit(t,o,(.08,.1),o["rp"]); d=o["rp"]**2; dT=(transit(t,o,(.08,.1),np.sqrt(d+1e-5))-transit(t,o,(.08,.1),np.sqrt(d-1e-5)))/2e-5; tm=t-t.mean(); X=np.column_stack([dT,T,T*tm,T*np.exp(-30*(t-t[0]))])
dep=[];R=[];Hs=[]
from scipy.ndimage import median_filter
for a,b in zip(e[:-1],e[1:]):
    q=s[k][:,(w>=a)&(w<b)]; q=np.where(np.isfinite(q),q,np.nanmedian(q,0)); y=q.sum(1); y/=np.median(y); r=y-median_filter(y,21); g=abs(r)<5*1.4826*np.median(abs(r)); H=np.linalg.pinv(X*g[:,None]); c=H@(y*g); dep.append((d+c[0]/c[1])*1e6); R.append((y-X@c)*g); Hs.append(H[0]/c[1])
dep=np.array(dep); R=np.array(R); Hs=np.array(Hs); bt=np.array([(Hs*R[:,j]).sum(1) for j in IDX])*1e6; x=.5*(e[1:]+e[:-1]); sd=bt.std(0); W=1/np.median(sd)**2*np.ones(len(x)); W=1/sd**2
for nm,M in (("flat spectrum",0*x),("Powell best fit with SO2",np.interp(x,A[:,0],A[:,1]*1e4)),("same, no clouds?",np.interp(x,A[:,0],A[:,4]*1e4) if A.shape[1]>4 else 0*x)):
    r=dep-M
    def st(r):
        z=[]
        for i in range(4,len(x)-4+1):
            lo_=slice(max(0,i-8),i); hi_=slice(i,min(len(x),i+8)); a=(r[...,hi_]*W[hi_]).sum(-1)/W[hi_].sum()-(r[...,lo_]*W[lo_]).sum(-1)/W[lo_].sum(); z.append(a)
        return np.array(z)
    v=st(r); bb=st(bt); sg=bb.std(1); z=v/sg; zb=abs((bb-bb.mean(1,keepdims=True))/sg[:,None]).max(0); i=np.argmax(abs(z)); i0=[j for j in range(4,len(x)-3)][i]
    ed=np.argmin(abs(e[4:len(x)-3]-10)); print("%-26s 10-11 minus 9-10: %+.0f +- %.0f (%.1f sigma) | largest break %+.0f +- %.0f at %.3f um, chance over all %d edges %.4f"%(nm,v[ed],sg[ed],z[ed],v[i],sg[i],e[i0],len(v),(zb>=abs(z[i])).mean()))
    # smooth decline against a jump at 10.0: line in wavelength 8.5-11.7 + jump
    g=(x>8.5); J=np.column_stack([np.ones(g.sum()),x[g]-10,(x[g]>10)*1.]); H=np.linalg.pinv(J*W[g][:,None]**.5)*W[g]**.5; print("      line + jump at 10.0 over 8.5-11.75: slope %+.0f +- %.0f ppm/um, jump %+.0f +- %.0f; line alone %+.0f +- %.0f ppm/um"%((H@r[g])[1],(bt[:,g]@H[1]).std(),(H@r[g])[2],(bt[:,g]@H[2]).std(),*(lambda G:((G@r[g])[1],(bt[:,g]@G[1]).std()))(np.linalg.pinv(J[:,:2]*W[g][:,None]**.5)*W[g]**.5)))
# floor
import csv
band=lambda a,b:(float((dep*W)[(x>=a)&(x<b)].sum()/W[(x>=a)&(x<b)].sum()),float((bt[:,(x>=a)&(x<b)]@(W[(x>=a)&(x<b)]/W[(x>=a)&(x<b)].sum())).std()))
print("our depths",{f"{a}-{b}":tuple(np.round(band(a,b))) for a,b in ((7,8),(8,9),(9,10),(10,10.5),(10.5,11),(10,11),(11,11.75))})
for f in sorted(glob.glob(P+"inhouse_reductions/WASP-39b*/spectrum/*.csv")):
    r=list(csv.reader(l for l in open(f) if l[:1]!="#")); print(f.split("/")[-1],r[0][:6],r[1][:6] if len(r)>1 else "")
np.savez("planet_full.npz",model=A,x=x,dep=dep,sd=sd,bt=bt)
