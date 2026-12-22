"""Ours minus the ERS supreme-SPOON box light curves with THE PAPER'S FIT on both: two-pixel bins, orbit fixed, quadratic limb darkening free with Gaussian priors of 0.1 about ExoTiC-LD (centres: the record's table),
linear trend with the white-light posterior as prior, jitter (error = residual scatter); then the two-pixel depths averaged on our bins. Block bootstrap paired, as boot_soss3.py.
usage: [ORD=1] boot_soss4.py paper|lin NAME=path ...   lin = same two-pixel bins, fixed LD, free trend"""
import sys,os; O="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch"
for p in ("/overnight/soss","/depth_offsets","/depth_offsets/round2"): sys.path.insert(0,O+p)
import h5py,numpy as np; from astropy.io import fits
import bootlib as X, lib as L, run_wasp39b as W, wasp39_soss_stage3 as S3
OR=int(os.environ.get("ORD","1")); K=4*(OR-1); mode=sys.argv[1]; paths=dict(a.split("=",1) for a in sys.argv[2:])
v=L.our_visit("WASP-39b_SOSS",f"order{OR}"); lo,hi,x=v["lo"],v["hi"],v["wave"]; w=1/(v["e_ours"]**2+v["e_pub"]**2); orb=W.carter_orbit(v["orbit"]["t0"])
with h5py.File(f"{W.ZEN}/3_SPECTROSCOPIC_LIGHT_CURVES/NIRISS_SOSS_Order{OR}/R100/S4_wasp39b_ap0_bg0_LCData.h5") as h: rl,ro=h["exotic-ld_quad"][()].astype(float),h["wave_low"][()].astype(float)
U=rl[[int(np.argmin(abs(ro-a))) for a in lo]]; raw={}
for n,p in paths.items():
    with fits.open(p) as f: raw[n]=(np.nanmedian(.5*(f[1+K].data+f[2+K].data),0),f[3+K].data.astype(float)) if f[1+K].data.shape[1]==2048 else (np.nanmedian(.5*(f[1+K].data+f[2+K].data),1),f[3+K].data.astype(float).T); t=f[9].data.astype(float)
t=t-2400000.5 if t[0]>2.4e6 else t
with h5py.File(f"{S3.S}/supreme-SPOON_box_stellar_spectra.h5") as h: raw["ERS"]=(.5*(h[f"wavelength_lower_order_{OR}"][0]+h[f"wavelength_upper_order_{OR}"][0]),h[f"flux_order_{OR}"][()])
nt=len(t); tm=(t-t.mean())
def gn(y,g,u0,pt=None,ld=True,it=8):
    """depth,u1,u2,c0,c1; Gaussian priors on u (0.1) and on (c0,c1)=pt; returns depth, influence, residual, trend and its covariance"""
    p=np.r_[.0212,u0,1.,0.]; s=1e-3; free=np.r_[True,ld,ld,True,True]
    for k in range(it):
        m=lambda q:X.transit(t,orb,q[1:3],np.sqrt(q[0]))*(q[3]+q[4]*tm); M=m(p); h=np.r_[1e-5,1e-3,1e-3]; J=[]
        for i in range(3): a,b=p.copy(),p.copy(); a[i]+=h[i]; b[i]-=h[i]; J.append((m(a)-m(b))/(2*h[i]))
        T=X.transit(t,orb,p[1:3],np.sqrt(p[0])); J=np.array(J+[T,T*tm]).T; r=np.where(g,y-M,0); s=1.4826*np.median(abs(r[g])) if k else s; A=J*g[:,None]/s**2; N=A.T@J; b=A.T@r
        if ld: N[[1,2],[1,2]]+=100.; b[1:3]+=100*(u0-p[1:3])
        if pt is not None: Q=np.linalg.inv(pt[1]); N[3:,3:]+=Q; b[3:]+=Q@(pt[0]-p[3:])
        i=np.flatnonzero(free); V=np.linalg.inv(N[np.ix_(i,i)]); p[i]+=V@b[i]
        if ld: p[1:3]=np.clip(p[1:3],0,1)
    r=np.where(g,y-m(p),0); return p[0],(V@A[:,i].T)[0],r,p[3:],V[-2:,-2:],np.sqrt(V[0,0])
rows={}
def pairs(wl,F):
    out=[]
    for k,(a,b) in enumerate(zip(lo,hi)):
        i=np.flatnonzero((wl>=a)&(wl<b)); i=i[np.nanmedian(F[:,i],0)>0]
        for j in range(0,len(i)-1,2): out.append((k,i[j:j+2]))
    return out
sets={}
for n,(wl,F) in raw.items():
    P=pairs(wl,F); base=np.r_[0:180,410:nt]; wh=np.nansum(F[:,np.unique(np.concatenate([i for _,i in P]))],1); wh=wh/np.median(wh[base]); g=np.logical_not(S3.clip5(wh)); q=gn(wh,g,U[len(U)//2]); pt=(q[3],q[4]) if mode=="paper" else None
    D=np.zeros(len(lo)); H=np.zeros((len(lo),nt)); R=[]; Wt=np.zeros(len(lo)); hs=[]
    for k,i in P:
        y=np.nansum(F[:,i],1); y=y/np.nanmedian(y[base]); g=np.logical_not(S3.clip5(y))&np.isfinite(y); q=gn(np.nan_to_num(y),g,U[k],pt,mode=="paper"); ww=1/q[5]**2; D[k]+=ww*q[0]; Wt[k]+=ww; hs.append((k,ww,q[1],q[2]))
    sets[n]=(D/Wt,[(k,ww/Wt[k],h,r-r.mean()) for k,ww,h,r in hs]); print(n,"white trend",q and pt and np.round(pt[0],6),"two-pixel bins",len(P),flush=True)
fm=np.array([np.nanmedian(np.nansum(raw["ERS"][1][:,(raw["ERS"][0]>=a)&(raw["ERS"][0]<b)],1))/max(1,((raw["ERS"][0]>=a)&(raw["ERS"][0]<b)).sum()) for a,b in zip(lo,hi)]); qs=np.digitize(fm,np.percentile(fm,[25,50,75])); S=X.stats(x,w,[qs==q for q in range(4)])
def boot(n,idx):
    o=np.zeros((len(idx),len(lo))); 
    for k,ww,h,r in sets[n][1]: o[:,k]+=ww*(r[idx]@h)
    return o*1e6
IDX={l:X.blocks(nt,l,1000,np.random.default_rng(l)) for l in (5,20,40)}; bt={n:{l:boot(n,j) for l,j in IDX.items()} for n in sets}
names=list(sets)
for i,a in enumerate(names):
    for b in names[i+1:]:
        d=(sets[a][0]-sets[b][0])*1e6; val=S@d; e=np.max([((bt[a][l]-bt[b][l])@S.T).std(0) for l in IDX],0); f=lambda j:f"{val[j]:+6.1f}+-{e[j]:4.1f}"
        print(f"[{mode}, order {OR}] {a:>14} - {b:<6} mean {f(0)} slope {f(1)} ({val[1]/e[1]:+.1f} sig) Q0 {f(2)} Q1 {f(3)} Q2 {f(4)} Q3 {f(5)}",flush=True)
np.savez(f"fit4_{mode}_o{OR}.npz",wave=x,**{n:s[0] for n,s in sets.items()})
