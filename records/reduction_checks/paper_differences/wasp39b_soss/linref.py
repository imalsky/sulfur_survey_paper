"""NIRISS linearity 0016 against 0017 on WASP-39b's own ramps: extra response d ln(slope)/d ln(flux) of the corrected ramp along the order 1 trace (box 25), in % and ppm of depth."""
import numpy as np,h5py,sys,glob; from astropy.io import fits
R="/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_"; ld=lambda f,k:np.nan_to_num(fits.getdata(R+f,k).astype(float))
c={k:ld(f"linearity_00{k}.fits",1) for k in ("16","17")}; sb={"16":ld("superbias_0181.fits",1),"17":ld("superbias_0200.fits",1)}; sat={"16":ld("saturation_0014.fits",1),"17":ld("saturation_0015.fits",1)}
cut=lambda a:a if a.shape[-2:]==(256,2048) else a[...,-256:,:2048]
print({k:(c[k].shape,sb[k].shape,sat[k].shape) for k in c})
u=sorted(glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_SOSS/uncal/*seg001*"))[0]
with fits.open(u,memmap=False) as h: d=np.median(h["SCI"].data[:40].astype(float),0)
g=np.arange(d.shape[0]); w=(g-g.mean())/((g-g.mean())**2).sum(); S={}
for k in c:
    C,B=cut(c[k]),cut(sb[k]); q=d-B
    ev=lambda x:sum(C[j]*x**j for j in range(len(C)))
    z=q[0]; f=lambda s:np.tensordot(w,ev(z*s+(q-z)*s),axes=(0,0)); S[k]=(f(1.),f(.99))
im=S["17"][0]; tr=np.array([np.argmax(np.convolve(np.nan_to_num(im[:150,x]),np.ones(25),"same")) for x in range(2048)])
from scipy.signal import medfilt; tr=medfilt(tr.astype(float),51).astype(int)
def box(a): return np.array([a[max(t-12,0):t+13,x].sum() for x,t in enumerate(tr)])
r={k:100*(np.log(box(S[k][0]))-np.log(box(S[k][1])))/(-np.log(.99)*100)*100-100 for k in S}
print("columns: red (left) to blue; response 0017 minus 0016 in %, then depth change ours-ERS in ppm (x 21400)")
for a in range(20,2020,200): m=slice(a,a+200); dd=np.median((r["17"]-r["16"])[m]); print(a,"flux %6.0f"%np.median(box(S["17"][0])[m]),"flux ratio 17/16 %.4f"%np.median((box(S["17"][0])/box(S["16"][0]))[m]),"response 16 %+.2f 17 %+.2f"%(np.median(r["16"][m]),np.median(r["17"][m])),"-> %+.0f ppm"%(214*dd))
