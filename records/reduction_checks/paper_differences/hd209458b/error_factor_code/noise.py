"""Noise of the 0.04 um channels, from integration-to-integration differences, for each Stage 1 variant of one segment: own extraction as Xue et al.
state it (line fitted per column beyond 13 rows, optimal weights from the median frame within 8 rows), and other extractions."""
import glob,sys,numpy as np
from astropy.io import fits
def go(flt,var):
    f=glob.glob(f"s1/{flt}_*_{var}/Stage1/S1_*/*rateints.fits")
    if not f: return
    with fits.open(f[0]) as h: d=h["SCI"].data[:,4:].astype(float); dq=h["DQ"].data[:,4:]
    L=np.load(f"lc{flt}.npz"); import h5py
    F={"444":"HD209458b_F444W","322":"HD209458b_F322W2"}[flt]
    s=glob.glob(f"/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/{F}/nrcalong/Stage3/S3_2026-12-18*/*/S3*SpecData.h5")[0]
    with h5py.File(s) as h: w=h["wave_1d"][:]; x=h["x"][:].astype(int)
    d=d[:,:,x]; g=((dq[:,:,x]&1)==0)&np.isfinite(d); n,ny,nx=d.shape; y=np.arange(ny,dtype=float)[:,None]
    med=np.nan_to_num(np.nanmedian(np.where(g,d,np.nan),0)); prof=np.clip(med-np.median(med[40:],0),0,None); yc0=np.nanargmax(np.nansum(prof,1)); m=np.where(abs(y-yc0)<6,prof,0); c=(m*y).sum(0)/m.sum(0); yc=np.polyval(np.polyfit(np.arange(nx),c,2),np.arange(nx))
    dead=np.logical_not(g.any(0)); med0=np.nan_to_num(np.nanmedian(np.where(g,d,np.nan),0)); d=np.where(g,d,med0)
    r=d-med0; sg=1.4826*np.median(np.abs(r),0); d=np.where(np.abs(r)>8*sg,med0,d)
    bgm=abs(y-yc)>13; A=np.stack([np.ones((ny,nx)),y-yc]); W=bgm*np.logical_not(dead)*1.
    S0=W.sum(0);S1=(W*(y-yc)).sum(0);S2=(W*(y-yc)**2).sum(0);D=S0*S2-S1**2
    b0=(d*W).sum(1);b1=(d*W*(y-yc)).sum(1); a=(S2*b0-S1*b1)/D; b=(S0*b1-S1*b0)/D
    q=d-(a[:,None]+b[:,None]*(y-yc)[None]); pr=np.clip(np.median(q,0),0,None)
    def spec(hw,kind):
        w_=(abs(y-yc)<=hw+.5)*np.logical_not(dead); p=pr*w_; p=p/p.sum(0)
        if kind=="opt": v=np.median(d,0)*1.+ (np.median(np.abs(np.diff(d,axis=0)),0)/.954)**2*0  # photon-like variance
        var=(np.median(np.abs(np.diff(d,axis=0)),0)*1.4826/2**.5)**2
        if kind=="opt": k=p/var*w_; k=np.where(np.isfinite(k),k,0)
        elif kind=="prof": k=p.copy()
        else: k=w_
        return (q*k).sum(1)/(p*k).sum(0) if kind!="box" else (q*k).sum(1)
    out=[]
    for hw,kind in((8,"opt"),(8,"prof"),(8,"box"),(5,"opt")):
        s=np.nan_to_num(spec(hw,kind)); B=np.stack([s[:,(w>=a_)&(w<b_)].sum(1) for a_,b_ in zip(L["wave_low"],L["wave_hi"])],1); B/=np.median(B,0)
        D_=np.diff(B,axis=0)/2**.5; D_=np.clip(D_,-6*D_.std(0),6*D_.std(0)); sd=D_.std(0)*1e6; C=np.corrcoef(D_,rowvar=False); k=len(C); out.append(sd); print(f"{flt} {var:16s} hw{hw} {kind:4s} sd {np.median(sd):6.0f} corr {(C.sum()-k)/k/(k-1):.3f}")
    return out
if __name__=="__main__":
    for flt in("444","322"):
        R={}
        for v in("base","norefpix","noglbs","deg1","std","nojump"):
            o=go(flt,v)
            if o: R[v]=o
        for v in R: r=R[v][0]/R["base"][0]; print(f"  {flt} {v:16s} sd over base: median {np.median(r):.3f} scatter {r.std():.3f}")
