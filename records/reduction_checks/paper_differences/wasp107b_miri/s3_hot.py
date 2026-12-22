"""Stage 3 with a spatial hot-pixel filter on each background-subtracted frame, before the optimal extraction (Dyrek et al. 2024, dyrek.txt "A spatial filter of outlier detection was then applied").
HOT = none | int5 | int3 | med5 | box5:  int: each integration, pixel against the median of its 7 neighbours along the dispersion (same detector column), N sigma of the local error;
med5: the same rule on the time-median frame, flagged pixels replaced in every integration; box5: each integration, 3x3 box median, 5 sigma of the frame residual (would eat the trace peak: worst case)."""
import os, sys; from pathlib import Path
import numpy as np; from scipy.ndimage import median_filter
def filt(F,E,mode,ax):
    size=[1,1,1]; size[ax]=7; out=F.copy(); n=int(mode[-1])
    if mode.startswith("int"):
        m=median_filter(F,size=size); r=F-m; s=np.median(abs(r-np.median(r,0)),0)*1.4826; s=np.maximum(s,np.nanmedian(E,0)); hit=abs(r-np.median(r,0)*0)>n*np.hypot(s,.02*abs(m)); out[hit]=m[hit]; return out,hit
    if mode.startswith("med"):
        M=np.nanmedian(F,0)[None]; m=median_filter(M,size=size); r=(M-m)[0]; k=median_filter(abs(r),size=tuple(s if s==1 else 41 for s in size[1:]))*1.4826; h=abs(r)>n*np.maximum(k,1e-9)
        mm=median_filter(F,size=size); out[:,h]=mm[:,h]; return out,np.broadcast_to(h,F.shape)
    if mode.startswith("box"):
        m=median_filter(F,size=(1,3,3)); r=F-m; s=1.4826*np.median(abs(r),axis=(1,2),keepdims=True); hit=abs(r)>n*s; out[hit]=m[hit]; return out,hit
def main():
    code=Path(sys.argv[1]).resolve(); sys.path.insert(0,str(code)); mode=os.environ["HOT"]; import reduce
    from eureka.S3_data_reduction import background as B
    orig=B.BGsubtraction
    def BGsubtraction(data,*a,**k):
        d=orig(data,*a,**k)
        if mode=="none": return d
        F=np.array(d.flux.values,float); bad=np.logical_not(np.isfinite(F)); F[bad]=0; ax=1 if F.shape[1]>F.shape[2] else 2; new,hit=filt(F,np.nan_to_num(np.array(d.err.values,float)),mode,ax)
        new[bad]=np.nan; d.flux.values=new; f=hit.mean(0); L=f.shape[1-(ax-1)] if False else None
        prof=np.nanmedian(np.nanmedian(F,0),axis=ax-1); c=int(np.argmax(prof)); g=f if ax==1 else f.T; core=g[:,max(c-4,0):c+5]
        print(f"HOT {mode}: shape {F.shape} dispersion axis {ax} centre {c}; replaced fraction all {hit.mean():.5f}, in the 9-column aperture {core.mean():.5f}; pixels replaced in >50% of integrations: {int((g>.5).sum())} all, {int((core>.5).sum())} aperture",flush=True)
        rows=np.array_split(core.mean(1),10); print("HOT aperture fraction along the dispersion",[round(float(q.mean()),5) for q in rows],flush=True); return d
    B.BGsubtraction=BGsubtraction; assert str(reduce.PRODUCTS).startswith("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107miri/box/"); reduce.run_stage(sys.argv[2],sys.argv[3],3)
if __name__=="__main__": main()
