"""Deep frames of the six SOSS visits on a log-like scale."""
import glob,sys,numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.io import fits
D="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
V=["HAT-P-12b","WASP-107b","WASP-39b","WASP-96b","TOI-1130b","WASP-166b"]
f,ax=plt.subplots(6,1,figsize=(20,20))
for a,v in zip(ax,V):
    d=fits.getdata(glob.glob(D+v+"_SOSS/exotedrf/firstpass/*/Stage2/*deepframe.fits")[0],2)
    m=np.nanpercentile(d,99.5)
    a.imshow(np.arcsinh(d/m*3000),origin="lower",aspect="auto",cmap="gray",vmin=-3,vmax=7); a.set_title(f"{v} max {m:.0f}")
plt.tight_layout(); plt.savefig(sys.argv[1],dpi=80)
