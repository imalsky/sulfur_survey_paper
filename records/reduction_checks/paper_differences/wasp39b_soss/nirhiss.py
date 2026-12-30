import h5py, numpy as np
Z="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_7709712_WASP-39b_SOSS_ERS/unpacked/zenodo_upload/zenodo_upload"
S=Z+"/2_STELLAR_SPECTRA/2.1_ALL_STELLAR_SPECTRA/"
with h5py.File(S+"nirHiss_stellar_spectra.h5") as h: F=h["flux_order_1"][()].astype(float); wn=h["wavelength_order_1"][()]; print("time",h["time"][()],h["time"].dtype)
with h5py.File(S+"supreme-SPOON_box_stellar_spectra.h5") as h: G=h["flux_order_1"][()].astype(float); ws=.5*(h["wavelength_lower_order_1"][0]+h["wavelength_upper_order_1"][0]); t=h["time"][()]
print("wl range",wn[[0,-1]],ws[[0,-1]],"NaN frac",np.isnan(F).mean(),"zeros",(F==0).mean())
n=F/np.nanmedian(F,0); g=G/np.nanmedian(G,0); a=np.nanmedian(n,1); b=np.nanmedian(g,1)
print("robust white, nirHiss scatter %.1e, SPOON %.1e"%(np.std(np.diff(a))/2**.5,np.std(np.diff(b))/2**.5))
c=[np.sum((a-b[k:k+518])**2) for k in range(20)]; print("sum sq by start",np.array(c)/min(c))
with h5py.File(Z+"/3_LIGHT_CURVES/3.1_WHITE_LIGHT_CURVES/nirHiss_white_light_curves.h5") as h:
    for k in h: print(k,h[k].shape, h[k][()][:3] if h[k].shape and h[k].shape[0]>3 else h[k][()])
with h5py.File(Z+"/3_LIGHT_CURVES/3.2_SPECTROSCOPIC_LIGHT_CURVES/nirHiss_spectroscopic_light_curves_order_1.h5") as h:
    for k in h: print(k,h[k].shape)
mad=np.nanmedian(abs(np.diff(n,axis=0)),0); print("per-column scatter pct",np.nanpercentile(mad,[5,50,95,99])); k=int(np.argmin(c)); r=n-a[:,None]; print("outlier frac >5 mad",np.nanmean(abs(r)>7*mad))
