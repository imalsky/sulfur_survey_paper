"""Which aperture on the ERS team's OWN median frame returns their box spectrum? Trace choices: their published trace, CRDS spectrace 0022/0023, ours; fractional-edge box 25 as jwst's SOSS box_extract."""
import numpy as np,h5py,sys; from astropy.io import fits
sys.path[:0]=["/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/round2","/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets"]
import wasp39_soss_stage3 as S3
Z="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_7709712_WASP-39b_SOSS_ERS/unpacked/zenodo_upload/zenodo_upload"
b,m=np.load(Z+"/7_MISC/7.1_EXAMPLE_BACKGROUNDS/supreme-SPOON_bkg_and_medframe.npy").astype(float)
with h5py.File(f"{S3.S}/supreme-SPOON_box_stellar_spectra.h5") as h: E=h["flux_order_1"][()]; wl=.5*(h["wavelength_lower_order_1"][0]+h["wavelength_upper_order_1"][0])
E0=np.nanmedian(E[np.r_[0:200,400:518]],0); print("ERS spec shape",E.shape,"wave ends",wl[5],wl[-5],"frame",m.shape,"frame median off trace",np.nanmedian(m[225:250,300:500]),np.nanmedian(m[225:250,1200:1600]))
with h5py.File(Z+"/1_REDUCTION/1.1_EXAMPLE_TRACES/supreme-SPOON_order_traces.h5") as h: K={k:h[k][()] for k in h}; print({k:v.shape for k,v in K.items()})
T={"their trace":np.interp(np.arange(2048),K["x"].ravel()[:len(K["order_1"].ravel())],K["order_1"].ravel())}
for v in ("0022","0023"):
    with fits.open(f"/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_spectrace_{v}.fits") as h:
        for x in h[1:]:
            if x.name!="TRACE" and "X" not in getattr(x.columns,"names",[]): continue
            print(v,x.name,x.header.get("SUBARRAY"),x.header.get("SPORDER"),x.columns.names,len(x.data))
            if x.header.get("SPORDER")==1 and (len(T)<2 or v not in str(T.keys())): X,Y=x.data["X"].astype(float),x.data["Y"].astype(float); s=np.argsort(X); T["CRDS "+v]=np.interp(np.arange(2048),X[s],Y[s]); print("   Y range",Y.min(),Y.max(),"X",X.min(),X.max())
def box(im,c,w=25):
    y=np.arange(im.shape[0])[:,None]; lo,hi=c-w/2,c+w/2; g=np.clip(np.minimum(y+.5,hi)-np.maximum(y-.5,lo),0,1); return np.nansum(im*g,0)
np.savez("deficit_in.npz",m=m,b=b,E0=E0,**{k.replace(" ","_"):v for k,v in T.items()})
c=range(20,2020,100); print("wave",[round(float(np.median(wl[i:i+100])),2) for i in c])
for k,t in T.items():
    t=t-(1792 if np.nanmedian(t)>1000 else 0)
    for d in (0,):
        r=E0/box(m,t+d); a=np.array([np.nanmedian(r[i:i+100]) for i in c]); print("%-12s"%k,"ERS/box -1 %:",np.round(100*(a/np.median(a[8:])-1),2)," bin scatter",round(100*float(np.nanmedian([np.nanstd(r[i:i+100])/np.nanmedian(r[i:i+100]) for i in c])),3),"minus their trace",np.round([np.median((t-T["their trace"])[i:i+100]) for i in c][::4],1))
