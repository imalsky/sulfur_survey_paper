import numpy as np
from astropy.io import fits
R="/scratch/imalsky/crds_cache/references/jwst/nircam/"
for v in ("HD189733b_F322W2","HD209458b_F322W2","HD209458b_F444W"):
    C=np.load(f"cube_{v}.npy",mmap_mode='r'); m=np.median(np.asarray(C[::10]).astype(float),0); sb=fits.getdata(R+"jwst_nircam_superbias_0211.fits",'SCI'); X=m-sb
    print(v,"ref rows 0-3 by amp, group:"); print(np.round([[np.nanmedian(X[g,:4,a*512+4:(a+1)*512-4]) for a in range(4)] for g in range(len(X))])); print(" left/right ref cols",np.round(np.nanmedian(X[:,:,:4],(1,2))),np.round(np.nanmedian(X[:,:,-4:],(1,2))),"bg rows 5-12",np.round([[np.nanmedian(X[g,5:12,a*512+4:(a+1)*512-4]) for a in range(4)] for g in range(len(X))]).tolist())
