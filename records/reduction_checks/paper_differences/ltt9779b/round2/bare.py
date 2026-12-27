"""Depths from the bare raw data: last minus first readout, column background, box sum, no pipeline at all. bare.py ROOT(for bins, orbit, limb darkening)"""
import sys; ROOT=sys.argv[1]
sys.path.insert(0,ROOT+"/code/reduction_pipeline")
import compare, least_squares_fit, reduce
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
import lib as L, numpy as np, glob, h5py
from astropy.io import fits
W="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/"
def cds(k): 
    with fits.open(W+f"uncal/jw03231001001_04102_00001-seg00{k}_nrs2_uncal.fits",memmap=False) as h: d=h["SCI"].data; return (d[:,6].astype(np.float32)-d[:,0].astype(np.float32)), h["INT_TIMES"].data["int_mid_BJD_TDB"].astype(float)
a,ta=cds(4); b,tb=cds(5); I=np.concatenate([a,b]); T=np.r_[ta,tb]; del a,b
v=L.our_visit("LTT9779b","nrs2"); n=len(v["time"]); print("integrations",len(I),n,"time offset days",np.median(T-v["time"]) if len(T)==n else None)
tr=np.load(W+"raw_trace.npy"); dist=abs(np.arange(32)[:,None]-tr[None,:]); h=h5py.File(glob.glob(ROOT+"/data/inhouse_reductions/LTT9779b/nrs2/Stage3/**/*SpecData.h5",recursive=True)[-1],"r"); wv=h["wave_1d"][()]; x=h["x"][()].astype(int)
import json; rec=[p for p in glob.glob(ROOT+"/data/inhouse_reductions/LTT9779b/nrs2/Stage3/**/*.json",recursive=True)]; bad=set(json.load(open(rec[0]))["masked_columns"]) if rec else set()
z=np.load(ROOT+"/final.npz"); idx=np.arange(n); m0=((idx<147)|(idx>1665)|np.isin(idx,[856,857]))
out={}
for bg,hw in ((8,4),(6,4),(8,3),(8,2)):
    J=I-np.nanmedian(np.where((dist>bg)[None],I,np.nan),1)[:,None,:]; med=np.median(J,0); s=1.4826*np.median(abs(J-med),0); J=np.where(abs(J-med)>5*s,med,J); C=np.where((dist<=hw)[None],J,0).sum(1)
    F=np.array([C[:,[c for c,l in zip(x,wv) if lo<=l<hi and c not in bad and c-5 not in bad]].sum(1) for lo,hi in zip(v["lo"],v["hi"])]); E=np.sqrt(abs(F))
    r=F/np.median(F,1)[:,None]; q=np.array([np.median(r[:,max(0,k-15):k+16],1) for k in range(n)]).T; sg=1.4826*np.median(abs(r-q),1)[:,None]; m=(abs(r-q)>5*sg)|m0[None]
    d,e,*_=L.fit_all(v["time"],F,E,m,v["orbit"],v["ld"]); w=v["wave"]
    for name,ref,re in (("published",v["d_pub"],v["e_pub"]),("our replica",z["their window 147-1665, glitch out"][0],z["their window 147-1665, glitch out"][1])):
        y=(d-ref)*1e6; ss=np.hypot(e,re)*1e6; p,Cv=np.polyfit(w,y,1,w=1/ss,cov=True); print(f"bare raw, background >{bg}, box {hw} minus {name:12s} mean {y.mean():+6.1f} slope {p[0]:+6.1f} +- {Cv[0,0]**.5:4.1f} about line {(y-np.polyval(p,w)).std():5.1f} error ratio {np.median(e/re):.3f}",flush=True)
