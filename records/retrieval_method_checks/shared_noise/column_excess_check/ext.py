"""Own column light curves and depths. usage: ext.py VISIT..."""
import sys, glob, re, ast, h5py, numpy as np, batman
D="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
def par(v):
    c=D+v+"/ecf/nrcalong/s5_sci/chunk00/"; e={}
    for l in open(glob.glob(c+"*.epf")[0]):
        s=l.split("#")[0].split()
        if len(s)>2:
            try: e[s[0]]=float(s[1])
            except ValueError: pass
    m=re.search(r"(?m)^manual_clip\s+(\[.*?\]\])",open(glob.glob(c+"*.ecf")[0]).read())
    return e, ast.literal_eval(m.group(1)) if m else []
def transit(t,e,rp,ld,exp):
    q=batman.TransitParams(); q.t0=e['t0'];q.per=e['per'];q.rp=rp;q.a=e['a'];q.inc=e['inc'];q.ecc=e.get('ecc',0.);q.w=e.get('w',90.);q.u=list(ld);q.limb_dark='quadratic'
    return batman.TransitModel(q,t,max_err=0.05,supersample_factor=3,exp_time=exp).light_curve(q)
if __name__=="__main__":
  for v in sys.argv[1:]:
    e,clip=par(v); h=h5py.File(glob.glob(D+v+"/nrcalong/Stage3/**/*SpecData.h5",recursive=True)[0]); L=h5py.File(glob.glob(D+v+"/nrcalong/Stage4_sci/*/ap*/*LCData.h5")[0])
    f=h['optspec'][:]; m=h['optmask'][:].astype(bool); s=h['stdspec'][:]; t=h['time'][:]-e['time_offset']; w=h['wave_1d'][:]; x=h['x'][:]
    f=np.where(m,np.nan,f)
    keep=np.ones(len(t),bool)
    for a,b in clip: keep[a:b]=False
    f,s,t=f[keep],s[keep],t[keep]
    med=np.nanmedian(f,0); cnt=med.copy(); f=f/med; s=s/np.nanmedian(s,0)
    white=np.nanmedian(f,1)
    r=f/white[:,None]-1; sd=1.4826*np.nanmedian(abs(r-np.nanmedian(r,0)),0); f[abs(r)>5*sd]=np.nan
    n=max(1,round(60/(np.median(np.diff(t))*86400))); N=len(t)//n
    T=t[:N*n].reshape(N,n).mean(1); F=np.nanmean(f[:N*n].reshape(N,n,-1),1); S=np.nanmean(s[:N*n].reshape(N,n,-1),1)
    ok=np.isfinite(F).all(0)&(sd>0)
    ld=np.stack([np.interp(w,L['wave_mid'][:],L['exotic-ld_quad'][:,q]) for q in (0,1)],1)
    F,S,w,x,ld,cnt=F[:,ok],S[:,ok],w[ok],x[ok],ld[ok],cnt[ok]
    g=np.isfinite(T); exp=n*np.median(np.diff(t))
    r0=e['rp']; dep=np.empty(len(w)); depS=dep.copy(); nv=dep.copy(); half=np.empty((2,len(w))); res=np.empty_like(F); W=np.empty_like(F)
    for i in range(len(w)):
        a=transit(T,e,r0,ld[i],exp); b=transit(T,e,r0*1.01,ld[i],exp); dd=r0**2*(1.01**2-1)
        A=[a,(b-a)/dd,a*(T-T.mean())]+([a*np.exp(-e['r1']*(T-T[0]))] if 'r1' in e else [])
        A=np.stack(A,1); P=np.linalg.pinv(A); c=P@F[:,i]; dep[i]=r0**2+c[1]/c[0]; res[:,i]=(F[:,i]-A@c)/c[0]; W[:,i]=P[1]
        nv[i]=(P[1]**2).sum()*res[:,i].var(ddof=A.shape[1]) ; cs=P@S[:,i]; depS[i]=r0**2+cs[1]/cs[0]
        for k,ha in enumerate((T<e['t0'],T>=e['t0'])):
            u=ha|(a>1-1e-7); Q=np.linalg.pinv(A[u]); cc=Q@F[u,i]; half[k,i]=r0**2+cc[1]/cc[0]
    np.savez("d_"+v+".npz",w=w,x=x,dep=dep,depS=depS,nv=nv,half=half,res=res.astype(np.float32),W=W.astype(np.float32),T=T,cnt=cnt,n=n,sd=sd[ok],t0=e['t0'])
    print(v,len(w),"n",n,N,"median depth",np.median(dep)*1e6,"noise/col",np.median(nv)**.5*1e6,flush=True)
