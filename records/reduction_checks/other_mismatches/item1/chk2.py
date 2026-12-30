import numpy as np,h5py
B1='/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_14779026/light_curves_and_models/Eureka_r1/Eureka_WASP-15_R100_lightcurves.h5'
B2='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/other_mismatches/tres4b_lc/light_curves_and_models/eureka/Eureka_R100_lightcurves.h5'
for B in (B1,B2):
  h=h5py.File(B)
  for d in ('NRS1','NRS2'):
    t=h[d+'_time'][:]; f=h[d+'_full_models'][:]; y=h[d+'_light_curves'][:]
    z=(f==0)
    print(B[-40:],d,'nan t',np.isnan(t).sum(),'zero-model pts per ch (min,max)',z.sum(1).min(),z.sum(1).max(), 'zero where t nan', (z.any(0)&np.isnan(t)).sum(), 'nan y',np.isnan(y).sum(), 'zero cols',z.any(0).sum())
