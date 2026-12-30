import numpy as np,h5py
B='/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_14779026/light_curves_and_models/Eureka_r1/Eureka_WASP-15_R100_lightcurves.h5'
h=h5py.File(B)
for d in ('NRS1','NRS2'):
  t=h[d+'_time'][:]; ok=np.isfinite(t)
  for k in ('light_curves','light_curves_err','full_models','polynom_models','transit_models'):
    a=h[d+'_'+k][10]; print(d,k,np.isnan(a).sum(),np.isnan(a[ok]).sum(), a[ok][:2])
  pol=h[d+'_polynom_models'][10][ok]; t=t[ok]; print(np.polyfit(t-t.mean(),pol,1), np.polyfit(t-t.mean(),pol,2), pol.min(),pol.max())
