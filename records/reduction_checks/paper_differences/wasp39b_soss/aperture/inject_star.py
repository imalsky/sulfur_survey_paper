"""Flat transit injected into the raw SOSS ramps. usage: inject_star.py core|all DELTA OUTDIR SEED
Added linear charge at group g: (f(t,column)-1) * S(y,x) * flat * tgroup*(g+1), S = our own out-of-transit rate image after background subtraction (ctl_noint cube).
core: only rows within 20 of the order 1 and 2 traces change (light outside stays: worst case for the 1/f steps). all: every pixel of S changes (all light outside is stellar: best case).
Then back through the linearity polynomial (Newton) to raw DN and floor(x+U[0,1))."""
import sys, os, glob, shutil; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/raw_injection")
import numpy as np; from pathlib import Path; from astropy.io import fits; import inject_uncal as I
kind,delta,out,seed=sys.argv[1],float(sys.argv[2]),sys.argv[3],int(sys.argv[4]); O="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/soss/"
z=np.load(O+"inject_f_%g.npz"%delta); f1,f2=z["f1"],z["f2"]; p=np.load(O+"star.npz"); S,t1,t2=p["S"],p["t1"],p["t2"]; C="/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_"
raw=sorted(glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_SOSS/uncal/*uncal.fits")); os.makedirs(out,exist_ok=True); rng=np.random.default_rng(seed)
h0=fits.getheader(raw[0]); flat=I._subarray_cut(Path(C+"flat_0275.fits"),"SCI",h0); flat[np.logical_not(np.isfinite(flat))]=1
y=np.arange(256)[:,None]; d1=abs(y-np.nan_to_num(t1,nan=-999)); d2=abs(y-np.nan_to_num(t2,nan=-999)); two=d2<d1; use=np.ones((256,2048),bool) if kind=="all" else (np.minimum(d1,d2)<=20)
use[252:]=0; use[:,:4]=0; use[:,-4:]=0; R=np.where(use,np.nan_to_num(S)*flat,0)
lin,_=I.linearity_coeffs(Path(C+"linearity_0017.fits"),h0); sat=I._subarray_cut(Path(C+"saturation_0015.fits"),"SCI",h0); sat[(I._subarray_cut(Path(C+"saturation_0015.fits"),"DQ",h0)&I.NO_SAT_CHECK)>0]=np.inf; sat[np.logical_not(np.isfinite(sat))]=np.inf
bias=np.nan_to_num(I._subarray_cut(Path(C+"superbias_0200.fits"),"SCI",h0)); k=0; tot=0
for path in raw:
    o=f"{out}/{os.path.basename(path)}"; shutil.copyfile(path,o+".partial"); dn=0.; want=0.
    with fits.open(o+".partial",mode="update") as h:
        tg=h[0].header["TGROUP"]; ng=h[0].header["NGROUPS"]; sci=h["SCI"].data; n=len(sci); assert h[0].header["INTSTART"]==k+1
        for i in range(n):
            r=sci[i].astype(float); q=r-bias; q-=np.median(q[:,252:],axis=(1,2))[:,None,None]    # group offset from the top reference rows
            fr=np.where(two,f2[k+i][None,:],f1[k+i][None,:])-1; add=fr[None]*R[None]*tg*(np.arange(ng)+1)[:,None,None]
            c=lin[:,None]; L=I._poly(c,q)[0]; new=q.copy(); target=L+add
            with np.errstate(all="ignore"):
                for _ in range(5): v,g=I._poly(c,new); new=new-(v-target)/g
                v,g=I._poly(c,new); good=np.isfinite(new)&(abs(v-target)<1e-4)&(g>0)
            good&=np.logical_not(np.maximum.accumulate(r>=sat,axis=0)); good&=(add!=0); dr=np.where(good,new-q,0); nv=np.where(good,np.floor(r+dr+rng.random(r.shape)),r); nv=np.clip(nv,0,65535)
            dn+=(nv-r).sum(); want+=dr.sum(); tot+=good.sum(); sci[i]=nv.astype(np.uint16)
        h["SCI"].header["INJSEED"]=seed; k+=n
    os.rename(o+".partial",o); print(os.path.basename(o),"raw DN added / wanted",round(dn),round(want),flush=True)
print("values changed",tot)
