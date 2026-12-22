"""Do the ERS and our box spectra differ in absolute flux the way the depths differ? If one keeps extra constant light e, depth changes by -D e/F. Order 1, 100-column groups, out of transit."""
import numpy as np,h5py,sys; from astropy.io import fits
sys.path[:0]=["/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/round2","/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets"]
import wasp39_soss_stage3 as S3
with h5py.File(f"{S3.S}/supreme-SPOON_box_stellar_spectra.h5") as h: E=h["flux_order_1"][()]; wl=.5*(h["wavelength_lower_order_1"][0]+h["wavelength_upper_order_1"][0])
X="/pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits"; oot=np.r_[0:180,400:537]
f0=np.nanmedian(E[oot],0)
for n in ("ctl","ctl_noint","bg","paper","paper_badpix"):
    h=fits.open("emul/"+n+X); d=h[3].data.astype(float); d=d if d.shape[1]==2048 else d.T; w=np.nanmedian(.5*(h[1].data+h[2].data).astype(float),0); f=np.nanmedian(d[oot],0)
    if w[0]*0+wl[0]>0 and (w[100]-w[1900])*(wl[100]-wl[1900])<0: f=f[::-1]
    r=f/f0; a=[np.nanmedian(r[i:i+100]) for i in range(20,2020,100)]; a=np.array(a)/np.median(a[8:]); print("%-13s"%n,"median flux ratio to ERS minus 1, %, red to blue:",np.round(100*(a-1),2))
print("wavelength at those columns",[round(float(np.nanmedian(wl[i:i+100])),2) for i in range(20,2020,100)])
