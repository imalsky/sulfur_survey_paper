import numpy as np,h5py,sys; from astropy.io import fits
sys.path[:0]=["/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/round2","/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets"]
import wasp39_soss_stage3 as S3,glob
oot=np.r_[0:180,400:537]; D={}
for f in sorted(glob.glob(f"{S3.S}/*_stellar_spectra.h5")):
    with h5py.File(f) as h:
        k=[q for q in h if q.startswith("flux_order_1")]; 
        if not k: print(f,list(h)); continue
        e=h["flux_order_1"][()]; w=h["wavelength_order_1"][()] if "wavelength_order_1" in h else .5*(h["wavelength_lower_order_1"][0]+h["wavelength_upper_order_1"][0])
    e=e if e.shape[-1]==np.asarray(w).shape[-1] else e.T; w=np.asarray(w); w=w if w.ndim==1 else w[0]; D[f.split("/")[-1][:-19]]=(w,np.nanmedian(e[:180],0))
h=fits.open("emul/paper/pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits"); d=h[3].data.astype(float); d=d if d.shape[1]==2048 else d.T; D["ours(paper)"]=(np.nanmedian(.5*(h[1].data+h[2].data).astype(float),0) if h[1].data.shape[1]==2048 else np.nanmedian(.5*(h[1].data+h[2].data).astype(float),1),np.nanmedian(d[oot],0))
B=np.arange(0.95,2.81,.15); rw,rf=D["supreme-SPOON_box"]
# flux per wavelength-independent pixel, medians in 0.15 um bins, ratio to SPOON box
print("bins",B[:-1].round(2)); m0=np.array([np.nanmedian(rf[(rw>=a)&(rw<b)]) for a,b in zip(B[:-1],B[1:])])
for n,(w,f) in D.items():
    if len(w)!=len(f): print(n,"length",len(w),len(f)); continue
    q=np.array([np.nanmedian(f[(w>=a)&(w<b)]) if ((w>=a)&(w<b)).any() else np.nan for a,b in zip(B[:-1],B[1:])])/m0; print("%-22s"%n,np.round(100*(q/np.nanmedian(q[:5])-1),2))
