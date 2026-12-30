"""Are the record's per-point errors the photon error times the fitted scatter multiplier? Its own residuals say so if chi2/N = 1 in every channel."""
import h5py, numpy as np, glob, sys
R="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo/Figure1_ExtendedFigure2_WhiteLightcurves_SpectroscopicLightcurves/"
V="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_MIRI_LRS/mirimage/"
print(sorted(glob.glob(V+"*"))); 
with h5py.File(R+"Eureka!_reduction-spectroscopic-light-curves.h5") as h:
    print(sorted(set(k.split("_")[0]+("_"+k.split("_")[1] if len(k.split("_"))>2 else "") for k in h)), len(h)); K=[k for k in h if k.endswith("0000")]; print(K,[h[k][()][:3] if np.ndim(h[k][()]) else h[k][()] for k in K])
    chi=[]
    for i in range(28):
        f=h[f"f_{i:04d}"][()]; ek=[k for k in K if "e" in k.split("_0")[0] and k!="f_0000"]; e=h[ek[0].replace("0000",f"{i:04d}")][()] if ek else None
        chi.append((h[f"w_{i:04d}"][()],np.nanmedian(f),np.nanmedian(e)/np.nanmedian(f)*1e6 if e is not None else np.nan))
    print(np.round(chi,3))
with h5py.File(R+"Eureka!-white-light-curve.h5") as h:
    f,m,e,r,re=[h[k][()] for k in("flux","best_fit_model","flux_error","residuals","residuals_error")]; z=(f-m)/e; print("white: chi2/N of the record's own residuals over its own errors",np.nanmean(z**2),"N",np.isfinite(z).sum(),"median err ppm",np.nanmedian(e/f)*1e6)
