import numpy as np
z=np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39drop/sky2.npz"); sk=z["sk"]; c=np.arange(72); BG=((c>=11)&(c<25))|((c>=48)&(c<61))
import astropy.io.fits as F; fl=F.getdata("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_flat_0789.fits",1).astype(float)
m=np.nanmean(sk/fl,0); m=m/np.nanmean(m[:,BG],1)[:,None]
for a,b in ((130,160),(160,220),(222,262),(262,300),(300,340),(340,380)): v=np.nanmedian(m[a:b],0); print(a,b,"sky/flat level by 4 columns, % from the side mean",[round(100*float(np.nanmean(v[i:i+4]))-100,2) for i in range(12,60,4)])
