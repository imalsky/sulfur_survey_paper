"""Integration-level 1/f step: size of the depth bias from a stationary light B outside the trace, predicted from the frames, and the measured transit part of the correction itself.
c_t = median over the unmasked rows of (I_t - w_t D). Stationary B gives c_t = (1-w_t) B, a deeper transit by N d B / F. Light that dims with the star gives 0."""
import numpy as np, sys, os; from astropy.io import fits; import pandas as pd
H=os.environ.get("EMUL_ROOT","/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/soss/emul6"); A="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_SOSS/exotedrf/firstpass/"; import glob
a,b=(np.load(f"{H}/{n}/cube.npy",mmap_mode="r") for n in ("ctl","ctl_noint")); N=int(os.environ.get("N","25"))
c=pd.read_csv(glob.glob(A+"pipeline_outputs_directory/Stage2/*centroids.csv")[0],comment="#"); w=np.load(A+"white_lcurve_order1.npy"); base=np.r_[0:191,537-128:537]; w=w/np.median(w[base])
y=np.arange(256)[:,None]; mask=np.zeros((256,2048),bool); T={}
for o in ("o1","o2","o3"):
    t=np.full(2048,np.nan); t[c.xpos.astype(int)]=c[f"ypos {o}"]; T[o]=t; mask|=abs(y-np.nan_to_num(t,nan=-999))<=20
mask[252:]=1; mask[:,:5]=1; mask[:,-5:]=1
D=np.nanmedian(b[base],0); Dm=np.where(mask,np.nan,D); par=y%2
import warnings; warnings.simplefilter("ignore")
B=np.array([np.nanmedian(np.where(par==p,Dm,np.nan),0) for p in (0,1)])     # level outside the trace
ct=np.array([[np.nanmedian((np.array(b[i])-np.array(a[i]))[p::2],0) for p in (0,1)] for i in range(537)])   # the correction applied, [t,parity,col]
g=np.clip(np.minimum(y+.5,T["o1"]+N/2)-np.maximum(y-.5,T["o1"]-N/2),0,1); F=np.nansum(D*g,0); f2=np.array([(g*(par==p)).sum(0) for p in (0,1)])
x=1-w; X=np.c_[x,np.ones(537),np.linspace(-1,1,537)]; Beff=np.array([[0]*2048]*2,float); Berr=Beff.copy()
for p in (0,1):
    q=np.linalg.lstsq(X,np.nan_to_num(ct[:,p]),rcond=None)[0]; r=np.nan_to_num(ct[:,p])-X@q; Beff[p]=q[0]; Berr[p]=r.std(0)*np.sqrt(np.linalg.inv(X.T@X)[0,0])
d=.0212; pred=(f2*B).sum(0)*d/F*1e6; meas=(f2*Beff).sum(0)*d/F*1e6; merr=np.sqrt((f2**2*Berr**2).sum(0))*d/F*1e6
wv=fits.getdata(f"{H}/ctl/pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits",1); wv=wv[:,0] if wv.shape[0]==2048 else wv[0]
np.savez("predict.npz",B=B,Beff=Beff,pred=pred,meas=meas,merr=merr,F=F,wave=wv,ct=ct,w=w,D=D,mask=mask)
print("cols  wave  B even/odd (DN/s)  B_eff even/odd  F  bias if stationary (ppm, deeper +)  transit part of the applied correction (ppm)")
for i in range(8,2040,127):
    s=slice(i,i+127); m=lambda v:float(np.nanmedian(v[...,s])); print(f"{i:5d} {m(wv):.2f}  {m(B[0]):+.3f} {m(B[1]):+.3f}   {m(Beff[0]):+.3f} {m(Beff[1]):+.3f}  {m(F):8.0f}  {m(pred):+7.1f}   {np.nanmean(meas[s]):+7.1f} +- {np.sqrt(np.nansum(merr[s]**2))/127:.1f}")
ok=np.isfinite(B[0])&np.isfinite(Beff[0]); print("slope of B_eff on B (1 = stationary light, 0 = light that dims with the star): %.3f; corr %.2f"%(np.polyfit(B.mean(0)[ok],Beff.mean(0)[ok],1)[0],np.corrcoef(B.mean(0)[ok],Beff.mean(0)[ok])[0,1]))
