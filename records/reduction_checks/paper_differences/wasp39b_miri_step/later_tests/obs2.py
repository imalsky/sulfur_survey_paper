"""Blank sky (obs 2, 16 arcsec away, 25 min after) against the transit visit: is there light at the trace columns that the side columns do not show? DN/s per pixel."""
import numpy as np
from astropy.io import fits
q=fits.open("obs2/jw02783002001_03103_00001-seg001_mirimage_uncal.fits"); s=q["SCI"].data[...,:,:72].astype(float); print(s.shape,q[0].header["TARGNAME"],q[0].header.get("TARG_RA"),q[1].header.get("RA_REF"),q[1].header.get("DEC_REF"))
h=fits.open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_MIRI_LRS/uncal/jw02783001001_04103_00001-seg009_mirimage_uncal.fits",memmap=True); print("obs1 ref",h[1].header.get("RA_REF"),h[1].header.get("DEC_REF"))
W=np.load("W39.npy",mmap_mode="r"); e=np.load("W39_meta.npz")["edges"]; tg=.159
o=np.diff(s[:,e],axis=1)/(np.diff(e)[None,:,None,None]*tg)  # int,win,row,col
A=np.asarray(W[-300:]).mean(0); rows=np.arange(180,330); col=lambda *r:np.concatenate([np.arange(a,b) for a,b in r]); BG=col((11,25),(48,61)); T=np.arange(31,42); NB=col((26,31),(42,47))
print("rows        sky obs2: trace cols - side cols (all groups 20-98) | near cols - side | early(0-29) late(69-98) | star flux/px obs1 | trace excess as % of star  | side level obs2/obs1")
G=[k for k in range(10) if e[k]>=20]
for a in range(190,300,10):
    r=slice(a,a+10); R=slice(a-180,a-170)
    def ex(w,c): z=o[:,w][:,:,r]; v=z[...,c].mean((1,3))-z[...,BG].mean((1,3)); v=v.mean(1); return v.mean(),v.std(ddof=1)/len(v)**.5
    st=(A[G][:,R][...,T].mean()-A[G][:,R][...,BG].mean()); x=ex(G,T); y=ex(G,NB); E=ex([0,1,2],T); L=ex([7,8,9],T); print("%d-%d  %+.2f+-%.2f | %+.2f+-%.2f | %+.2f+-%.2f %+.2f+-%.2f | %.1f | %+.2f+-%.2f %% | %.4f"%(a,a+9,*x,*y,*E,*L,st,100*x[0]/st,100*x[1]/st,o[:,G][:,:,r][...,BG].mean()/A[G][:,R][...,BG].mean()))
