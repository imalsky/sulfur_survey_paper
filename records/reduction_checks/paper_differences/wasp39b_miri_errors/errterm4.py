"""Raw optimal-extraction errors from the record's own Stage 2 file (segment 2), with Eureka! 0.9's formulas at gain 3.1."""
import h5py, numpy as np
from astropy.io import fits
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; B=P+"records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo/"; R=B+"Figure1_ExtendedFigure2_WhiteLightcurves_SpectroscopicLightcurves/"
with fits.open(B+"ExtendedFigure1_BackgroundModeling_Subtraction/jw02783001001_04103_00001-seg002_mirimage_calints.fits") as h:
    d=h["SCI"].data[:,140:393,11:60].astype(float); v=h["VAR_RNOISE"].data[:,140:393,11:60].astype(float); dq=h["DQ"].data[:,140:393,11:60]; w=h["WAVELENGTH"].data[140:393,36]; T=h[0].header["EFFINTTM"]; t=h["INT_TIMES"].data["int_mid_BJD_TDB"]+2400000.5
g=3.1; bad=(dq%2==1)|np.logical_not(np.isfinite(d)); d=np.where(bad,np.nan,d)*T*g; v0=v*T*g*g; c=36-11   # rate2count scales v0 by T once (bright2flux.py:39 in 0.9)
cols=np.arange(d.shape[2]); bgc=abs(cols-c)>11; bg=np.nanmean(d[:,:,bgc],2)[:,:,None]; s=d-bg; ap=slice(c-5,c+5); med=np.nanmedian(s,0)[:,ap]; prof=np.clip(med,0,None); prof/=prof.sum(1,keepdims=True)
def err(v0):
    var=abs(prof[None]*np.nansum(s[:,:,ap],2)[:,:,None]+bg)+v0[:,:,ap]; ok=np.isfinite(s[:,:,ap]); den=np.where(ok,prof**2/var,0).sum(2); return np.sqrt((prof*ok).sum(2)/den), np.where(ok,prof*np.nan_to_num(s[:,:,ap])/var,0).sum(2)/den
E,F=err(v0); E2,_=err(v0*T); er=np.load("eratio.npy")
with h5py.File(R+"Eureka!_reduction-spectroscopic-light-curves.h5") as h:
    tt=h["time"][()]; k=np.abs(tt[None]-t[:,None]).argmin(1); k=k[np.abs(tt[k]-t)<1e-5]; print("matched",len(k)); q=[]
    for i in range(28):
        m=(w>=5+.25*i)&(w<5.25+.25*i)&np.isfinite(E).all(0); raw=np.median(np.sqrt((E[:,m]**2).sum(1))/m.sum()); raw2=np.median(np.sqrt((E2[:,m]**2).sum(1))/m.sum()); fl=np.median(F[:,m].mean(1)); rf,re=np.nanmedian(h[f"f_{i:04d}"][()][k]),np.nanmedian(h[f"fe_{i:04d}"][()][k]); q.append((5.125+.25*i,fl/rf,(re/rf)/(raw/fl),1/(1+er[i]),(re/rf)/(raw2/fl)))
q=np.array(q); print("wave | flux(e- at 3.1)/record flux | record frac error / raw error from its own calints | the same from ours | with read noise scaled by T^2"); print(np.round(q,3)); print("median",np.round(np.median(q,0),3),"correlation of columns 3 and 4 %.3f"%np.corrcoef(q[:,2],q[:,3])[0,1])
