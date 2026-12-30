"""Slope of the difference between every pair of ERS order-1 transmission spectra and ours, 0.9-2.8 um, on common 0.05 um bins.
Errors formal (independent photon errors, so too large for a shared data set); the bin scatter about the line is given too."""
import h5py,glob,numpy as np,re,sys
Z="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_7709712_WASP-39b_SOSS_ERS/unpacked/zenodo_upload/zenodo_upload/4_TRANSMISSION_SPECTRA/"
if len(sys.argv)>1:
    for f in sorted(glob.glob(Z+"*order_1.h5")):
        h=h5py.File(f); print(f.split("/")[-1],{k:(v.shape if hasattr(v,"shape") else list(v)) for k,v in h.items()},dict(h.attrs))
    sys.exit()
E=np.arange(0.9,2.81,0.05); C=(E[1:]+E[:-1])/2; D={}
for f in sorted(glob.glob(Z+"*_R_300_order_1.h5")):
    h=h5py.File(f); w,d,e=(np.asarray(h[k+"_order_1"][:],float).ravel() for k in ("wavelength","transit_depth","transit_depth_err"))
    s=1e6 if np.nanmedian(d)<1 else 1; d,e=d*s,e*s; o=np.isfinite(d*e)&(e>0); y=[];q=[]
    for a,b in zip(E[:-1],E[1:]):
        m=o&(w>=a)&(w<b); v=1/e[m]**2; y.append((v*d[m]).sum()/v.sum() if m.any() else np.nan); q.append(v.sum()**-.5 if m.any() else np.nan)
    D[f.split("/")[-1].split("_trans")[0]]=(np.array(y),np.array(q)); print(f.split("/")[-1],"n",o.sum(),"range %.2f-%.2f"%(w[o].min(),w[o].max()),"median %.0f err %.0f"%(np.median(d[o]),np.median(e[o])))
K=list(D); print("%-20s"%"slope a-b ppm/um"+"".join("%22s"%k[:12] for k in K))
for a in K:
    r="%-20s"%a
    for b in K:
        d=D[a][0]-D[b][0]; s=np.hypot(D[a][1],D[b][1]); m=np.isfinite(d*s); p,c=np.polyfit(C[m],d[m],1,w=1/s[m],cov="unscaled"); x2=(((d-np.polyval(p,C))[m]/s[m])**2).sum()/(m.sum()-2)
        r+="%22s"%("" if a==b else "%+.0f+-%.0f(sc %.0f)"%(p[0],c[0,0]**.5,(c[0,0]*x2)**.5))
    print(r)
print("mean depth of each",{k:round(float(np.nanmean(v[0]))) for k,v in D.items()})
