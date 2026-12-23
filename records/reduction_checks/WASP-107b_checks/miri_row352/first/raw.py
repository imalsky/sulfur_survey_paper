"""Rates straight from the raw uncal ramps: no reference files, no jump step, no flags. usage: raw.py VISIT N0 N1 (segments)
raw/<visit>_<seg>.npz: ls, first, second = least-squares slope over groups 1..n-2, their first and second half; rows 300-392, cols 4-67 (DN/group)"""
import sys, glob, numpy as np
from astropy.io import fits
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; W=P+"scratch/w107_row_overnight/"
v=sys.argv[1]
for f in sorted(glob.glob(P+f"data/inhouse_reductions/{v}_MIRI_LRS/uncal/*uncal.fits"))[int(sys.argv[2]):int(sys.argv[3])]:
    seg=f.split("-")[-1][:6] if "-seg" in f else "seg"; h=fits.open(f,memmap=True,do_not_scale_image_data=True); s=h["SCI"]; bz=s.header.get("BZERO",0); n,ng=s.shape[:2]; o={k:[] for k in("ls","first","second")}
    t=h["INT_TIMES"].data["int_mid_BJD_TDB"]
    a,b=1,ng-1; mid=(a+b)//2
    def w(a,b): x=np.arange(a,b)-np.mean(np.arange(a,b)); q=np.zeros(ng); q[a:b]=x/(x@x); return q
    q=np.stack([w(a,b),w(a,mid),w(mid,b)])
    for i in range(0,n,50):
        d=np.asarray(s.section[i:min(i+50,n),:,300:393,4:68]).astype(np.float32)+bz; r=np.einsum("kg,igyx->kiyx",q,d)
        for k,z in zip(o,r): o[k].append(z.astype(np.float32))
    np.savez_compressed(W+f"raw/{v}_{seg}.npz",t=t,row0=300,col0=4,**{k:np.concatenate(z) for k,z in o.items()}); print(v,seg,n,ng,flush=True)
