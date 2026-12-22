"""Box extraction (25 rows, fractional edges) of a saved Stage 2 cube about our trace (own) or the CRDS spectrace_0023 trace (crds), orders 1 and 2. usage: trace_ext.py ROOT NAME ; writes NAME/own.fits and NAME/crds.fits in the Stage 3 layout"""
import sys,glob; import numpy as np,pandas as pd; from astropy.io import fits
R,n=sys.argv[1:3]; c=np.load(f"{R}/{n}/cube.npy",mmap_mode="r"); s3=f"{R}/{n}/pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits"
A="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_SOSS/exotedrf/firstpass/"; d=pd.read_csv(glob.glob(A+"pipeline_outputs_directory/Stage2/*centroids.csv")[0],comment="#"); x=np.arange(2048); T={"own":{},"crds":{}}
with fits.open("/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_spectrace_0023.fits") as h:
    for o in (1,2):
        X,Y=(h[o].data[k].astype(float) for k in "XY"); s=np.argsort(X); T["crds"][o]=np.interp(x,X[s],Y[s]); q=np.full(2048,np.nan); q[d.xpos.astype(int)]=d[f"ypos o{o}"]; T["own"][o]=q
        dd=T["crds"][o]-q; print("order",o,"CRDS minus our trace, rows, by 400 columns",[round(float(np.nanmedian(dd[a:a+400])),2) for a in range(0,2000,400)])
y=np.arange(256)[:,None]
for k in T:
    with fits.open(s3) as h:
        for o in (1,2):
            t=T[k][o]; g=np.clip(np.minimum(y+.5,t+12.5)-np.maximum(y-.5,t-12.5),0,1); g=np.nan_to_num(g).astype(np.float32); f=np.array([np.nansum(c[i]*g,0) for i in range(len(c))]); e=3+4*(o-1); old=h[e].data; new=f.T if old.shape[0]==2048 else f
            z=np.logical_not(np.isfinite(old))|((np.nan_to_num(t)==0)[:,None] if old.shape[0]==2048 else (np.nan_to_num(t)==0)[None]); r=np.nanmedian(np.where(z,np.nan,new/old),1 if old.shape[0]==2048 else 0); print(k,"order",o,"flux / Stage 3 flux by 400 columns",[round(float(np.nanmedian(r[a:a+400])),4) for a in range(0,2000,400)]); h[e].data=np.where(z,np.nan,new)
        h.writeto(f"{R}/{n}/{k}.fits",overwrite=True)
