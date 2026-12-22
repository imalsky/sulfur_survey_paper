import numpy as np; from astropy.io import fits
X="/pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits"; a=fits.open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/flat_offsets/soss/var/V5_ers_order_box25"+X); b=fits.open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/soss/emul/ctl"+X)
for k in (3,7):
    x,y=a[k].data.astype(float),b[k].data.astype(float); m=np.isfinite(x)&np.isfinite(y)&(x!=0); r=y[m]/x[m]-1; print(a[k].name,"max |ratio-1| %.2e, rms %.2e, equal share %.4f"%(abs(r).max(),r.std(),(r==0).mean()))
