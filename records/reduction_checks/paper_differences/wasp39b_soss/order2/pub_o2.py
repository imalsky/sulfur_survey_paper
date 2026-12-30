"""Published order 2 spectra (R=300), slope over 0.636-0.8436 um and mean, each against ours (depths of the 25 bins)."""
exec(open("ord2.py").read().split('if __name__=="__main__":')[0]); import glob
Z="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_7709712_WASP-39b_SOSS_ERS/unpacked/zenodo_upload/zenodo_upload/4_TRANSMISSION_SPECTRA/"
def own(n):
    a=[]
    for k,i in units(D[n][0],"R100"): y=lc(D[n][1],i); g=np.logical_not(bad(y)); J=des["lin"][k][0]; c=np.linalg.lstsq(J[g],y[g],rcond=None)[0]; a.append((.0212+c[0]/c[1])*1e6)
    return np.array(a)
R={"ours":own("ours"),"ERS box refit":own("box"),"ERS ATOCA refit":own("atoca")}; E={}
for f in sorted(glob.glob(Z+"*_R_300_order_2.h5")):
    with h5py.File(f) as h:
        K={k:np.array(h[k]).ravel() for k in h}; n=f.split("/")[-1].split("_trans")[0]; wk=[k for k in K if "wave" in k.lower() and "err" not in k.lower()][0]; dk=[k for k in K if ("dppm" in k.lower() or "depth" in k.lower()) and "err" not in k.lower()][0]; ek=[k for k in K if "err" in k.lower() and "wave" not in k.lower()][0]
    a,d,e=(K[k].astype(float) for k in (wk,dk,ek)); s=1e6 if np.nanmedian(d)<1 else 1; d,e=d*s,e*s; o=[];oe=[]
    for u,v_ in zip(lo,hi): m=(a>=u)&(a<v_)&np.isfinite(d+e)&(e>0); q=1/e[m]**2 if m.any() else np.array([np.nan]); o.append((d[m]*q).sum()/q.sum() if m.any() else np.nan); oe.append(q.sum()**-.5 if m.any() else np.nan)
    R[n],E[n]=np.array(o),np.array(oe)
for n in R:
    r=R[n]-R["ERS box refit"]; r2=R[n]-R["ours"]; g=np.isfinite(r); ww=wr*g; xm=(ww*x).sum()/ww.sum(); s=ww*(x-xm)/(ww*(x-xm)**2).sum(); z=np.nan_to_num; e=np.sqrt((s**2*z(E[n])**2).sum()) if n in E else np.nan; print("%-22s bins %d: minus ERS box slope %+5.0f, minus ours %+5.0f ; own quoted slope error %.0f ; mean minus ours %+.0f"%(n,g.sum(),s@z(r),s@z(r2),e,(ww*z(r2)).sum()/ww.sum()))
