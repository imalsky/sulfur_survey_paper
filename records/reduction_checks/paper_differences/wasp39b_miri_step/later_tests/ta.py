import numpy as np,glob
from astropy.io import fits
for f in sorted(glob.glob("obs2/*0[14]*uncal.fits")):
    h=fits.open(f); s=h["SCI"].data[...,:72].astype(float) if h["SCI"].data.shape[-1]>=72 else h["SCI"].data.astype(float); d=s[0,-2]-s[0,1]; d=d-np.median(d); i=np.unravel_index(np.argmax(np.where(np.isfinite(d),d,0)),d.shape); print(f[5:],h[0].header.get("FILTER"),h[0].header.get("EXP_TYPE"),s.shape,"peak row,col",i,"value",d[i],"box at rows 200-280 cols 31-41 mean",round(d[200:281,31:42].mean(),2) if d.shape[0]>300 else "")
