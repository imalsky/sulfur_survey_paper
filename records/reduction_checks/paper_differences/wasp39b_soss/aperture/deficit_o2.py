"""Order 2: which 25-row aperture returns the ERS order 2 box flux from their own median frame, by wavelength; and the wavelength scale."""
import sys; O="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch"; sys.path[:0]=[O+p for p in ("/overnight/soss","/depth_offsets","/depth_offsets/round2")]
import numpy as np,h5py; from astropy.io import fits; import wasp39_soss_stage3 as S3
D=np.load("deficit_in.npz"); print({k:D[k].shape for k in D.files}); m=np.nan_to_num(D["m"])
y=np.arange(256)[:,None]; box=lambda t,w=25:(m*np.nan_to_num(np.clip(np.minimum(y+.5,t+w/2)-np.maximum(y-.5,t-w/2),0,1))).sum(0)
with h5py.File(f"{S3.S}/supreme-SPOON_box_stellar_spectra.h5") as h: F=h["flux_order_2"][()]; wl=.5*(h["wavelength_lower_order_2"][0]+h["wavelength_upper_order_2"][0]); 
E=np.nanmedian(np.r_[F[:180],F[410:]],0); print(F.shape,wl[:3],wl[-3:])
with fits.open("/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_spectrace_0023.fits") as h: q=h[2].data; s=np.argsort(q["X"]); X,Y,W=(q[k][s].astype(float) for k in ("X","Y","WAVELENGTH"))
x=np.arange(2048); ty=np.interp(x,X,Y,left=np.nan,right=np.nan); tw=np.interp(x,X,W); st=np.load("star.npz")["t2"]
f=fits.open("emul6/ctl/pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits"); ow=.5*(f[5].data+f[6].data)[0]; of=np.nanmedian(f[7].data,0)
# columns of the ERS order 2 spectrum: match on the reference wavelength
if len(E)==2048: col=x
else: o=np.argsort(tw); col=np.interp(wl,tw[o],x[o]).round().astype(int)
print("columns",col[:3],col[-3:]); scale=None
for name,t in (("CRDS",ty),("ours",st),*[(f"CRDS{d:+.1f}",ty+d) for d in (-2,-1,-.5,.5,1,2)]):
    b=box(t)[col]; r=E/b; g=(wl>.6)&(wl<.87)&np.isfinite(r); r0=np.nanmedian(r[g]); print(f"{name:9s}",[(a,round(100*(float(np.nanmedian(r[(wl>=a)&(wl<a+.03)]))/r0-1),2)) for a in np.arange(.6,.85,.03).round(2)])
r=[]
for a in np.arange(.6,.85,.03):
    k=(wl>=a)&(wl<a+.03); c=np.median(col[k]).astype(int); r.append((round(a,2),"ours minus ERS wavelength at the same column, nm",round(1e3*(ow[c]-wl[np.argmin(abs(col-c))]),2) if len(ow)==2048 else "-"))
print(r, "our order 2 wave length",len(ow))
