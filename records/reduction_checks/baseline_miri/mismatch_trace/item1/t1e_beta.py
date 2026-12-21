"""Time-correlated (red) noise of the band light curves: beta = rms of residuals binned by N points / (white expectation rms/sqrt(N) * sqrt(M/(M-1))), per band, five visits."""
import sys; sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item1")
import h5py, numpy as np
from lcfit5 import *
for key in VISITS:
    with h5py.File(s3file(key), "r") as f:
        op=f["optspec"][:].astype(float); mk=f["optmask"][:].astype(bool); w=f["wave_1d"][:].astype(float); t=f["time"][:].astype(float)
    op[mk]=np.nan
    fit=Fitter(t,key)
    white=np.nansum(op[:,(w>5)&(w<10)],1); white/=np.nanmedian(white)
    opf=np.where(np.isfinite(op),op,np.nanmedian(op,0)[None,:]*white[:,None])
    line=[]
    for lo,hi in ((5,9),(9,10),(10,11),(11,12)):
        s=(w>=lo)&(w<hi); lc=opf[:,s].sum(1)
        d,e,rms=fit.fit(lc)
        f_=lc[fit.keep]/np.nanmedian(lc[fit.keep]); rp=np.sqrt(d/1e6)
        tr=fit.transit(rp); A=fit.A*tr[:,None]; ok=np.isfinite(f_)
        c=np.linalg.lstsq(A[ok],f_[ok],rcond=None)[0]; r=(f_-A@c)[ok]
        s0=r.std(); betas=[]
        for N in (10,20,40):
            M=len(r)//N; rb=r[:M*N].reshape(M,N).mean(1)
            betas.append(rb.std()/(s0/np.sqrt(N)*np.sqrt(M/(M-1))))
        line.append(f"{lo}-{hi}: beta(10,20,40) = {betas[0]:.2f},{betas[1]:.2f},{betas[2]:.2f}")
    print(key, " | ".join(line))
