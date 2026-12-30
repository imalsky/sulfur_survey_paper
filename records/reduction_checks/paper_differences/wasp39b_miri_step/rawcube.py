"""Slope cubes straight from the raw ramps (rows 130-399, all 72 columns), no reference files except where a linearity file is named.
usage: rawcube.py TARGET OUTNPZ [maxfiles]"""
import sys,glob,numpy as np
from astropy.io import fits
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; tgt,out=sys.argv[1:3]; fs=sorted(glob.glob(P+f"data/inhouse_reductions/{tgt}/uncal/*mirimage_uncal.fits"))
if len(sys.argv)>3: fs=fs[-int(sys.argv[3]):]
ref=lambda f:fits.getdata(f,1)[:,528+130:528+400,:72].astype(np.float32)
CU=ref(P+"records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults/MIRI_LRS_ECFs/jwst_miri_linearity_slitless_pmap1084_WASP107b.fits"); DF=ref("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_linearity_0032.fits")
ng=fits.getheader(fs[0],"SCI")["NAXIS3"]; W={"all":(5,ng-1),"early":(5,5+(ng-6)//3),"mid":(5+(ng-6)//3,5+2*(ng-6)//3),"late":(5+2*(ng-6)//3,ng-1),"no5":(0,ng-1),"last":(5,ng)}
def wt(a,b): k=np.arange(ng,dtype=float); m=(k>=a)&(k<b); k=k-k[m].mean(); return (np.where(m,k,0)/(k[m]**2).sum()).astype(np.float32)
R={k:[] for k in list(W)+["deflin","custom"]}; ramp=0; n=0
for f in fs:
    with fits.open(f,memmap=False) as h: d=h["SCI"].data[:,:,130:400,:].astype(np.float32)
    for k,v in W.items(): R[k].append(np.tensordot(d,wt(*v),axes=(1,0)))
    for k,c in (("deflin",DF),("custom",CU)):
        o=np.empty((len(d),)+d.shape[2:],np.float32); w=wt(*W["all"])
        for i in range(len(d)):
            x=d[i]; y=c[4][None]
            for j in (3,2,1,0): y=y*x+c[j][None]
            o[i]=np.tensordot(w,y,axes=(0,0))
        R[k].append(o)
    ramp=ramp+d.sum(0,dtype=np.float64); n+=len(d); print(f.split("/")[-1],len(d),flush=True); del d
np.savez(out,ramp=(ramp/n).astype(np.float32),wins=np.array([f"{k} {v[0]}-{v[1]}" for k,v in W.items()]),**{k:np.concatenate(v) for k,v in R.items()}); print("saved",ng,W)
