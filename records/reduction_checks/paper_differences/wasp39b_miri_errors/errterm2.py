"""Channel by channel: chi2/N of the record's own residuals; our raw errors against the record's errors divided by the scatter multiplier."""
import h5py, numpy as np, xarray as xr, glob, re
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; R=P+"records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo/Figure1_ExtendedFigure2_WhiteLightcurves_SpectroscopicLightcurves/"
L=open(P+"records/reduction_checks/baseline_miri/pilot_w39/logs/compare_lc_rec.log").read(); er=np.array([float(x) for x in re.findall(r"ours/record - 1 median ([+-][0-9.]+)",L)])
out=[]
with h5py.File(R+"Eureka!_reduction-spectroscopic-light-curves.h5") as h:
    for i in range(28):
        f,m,e=(h[f"{k}_{i:04d}"][()] for k in ("f","model","fe")); r=(f-m); out.append((h[f"w_{i:04d}"][()],np.nanmean((r/e)**2),np.nanstd(r)/np.nanmedian(f)*1e6))
o=np.array(out); print("record channels: chi2/N of own residuals over own errors: mean %.4f, min %.4f, max %.4f"%(o[:,1].mean(),o[:,1].min(),o[:,1].max()))
print("our raw error over the record's, 28 channels then white:",np.round(1+er,3)); np.save("eratio.npy",er)
