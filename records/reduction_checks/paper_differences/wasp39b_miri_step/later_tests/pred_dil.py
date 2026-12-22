"""Prediction of the sky-shape dilution in every visit (blank-sky shape of obs 2 scaled to that visit's side level) against the measured depth change when the level under the trace is left free."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/mismatch_trace/item1")
import numpy as np,h5py,pickle; from lcfit5 import s3file,orbit; from astropy.io import fits
exec(open("sky_in_obs1.py").read().split("for flat in")[0]); m=sk.mean(0); lev=np.nanmean(m[:,BG],1); shp=m/lev[:,None]-1; es=np.std([k/np.nanmean(k[:,BG],1)[:,None]-1 for k in sk],0,ddof=1)/10**.5; rows=np.arange(180,330)
B={"9-10":(9,10),"10-10.5":(10,10.5),"10-11":(10,11)}
for k in ("W39","H12","W80","W107","H209"):
    with h5py.File(s3file(k),"r") as f: wl=dict(zip(f["x"][:].astype(int),f["wave_1d"][:].astype(float)))
    W=np.array([wl.get(r,np.nan) for r in rows]); im=I[k]; sd=np.nanmean(im[:,BG],1); d=orbit(k)["rp"]**2*1e6
    S,_=pickle.load(open(f"joint_{k}_l.pkl","rb")); out=k
    for b,(a_,b_) in B.items():
        r=(W>=a_)&(W<b_); F=(im[r][:,AP]-sd[r,None]).sum(); x=(shp[r][:,AP]*sd[r,None]).sum()/F; e=np.sqrt(((es[r][:,AP]*sd[r,None])**2).sum())/F
        q=S["all","flat"][b][0]-S["all","box"][b][0]; qe=(S["all","flat"][b][1]-S["all","box"][b][1]).std(); out+=" | %s predicted %+.0f +- %.0f measured %+.0f +- %.0f"%(b,d*x,d*e,q,qe)
    print(out)
