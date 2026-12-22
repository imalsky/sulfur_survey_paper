"""Per bin and visit: sky level L, star F, the extra light e = s*L - A/T under the trace, and the depth bias in a box and with optimal weights p/(p+L)."""
import json,glob,numpy as np,h5py,csv,sys; from astropy.io import fits
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/"; P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; D=P+"scratch/overnight/w39drop/"; c=np.arange(72); BG=((c>=11)&(c<25))|((c>=48)&(c<61)); AP=abs(c-36)<=5
fl=fits.getdata("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_flat_0789.fits",1).astype(float); fl=np.where(np.isfinite(fl)&(fl>0),fl,1)
J=[d for d in json.load(open(B+"blank/res.json")) if "KELT" not in d["target"] and "ZZ" not in d["target"]]; Z=np.load(B+"blank/mean.npz"); T=np.array([d["tint"] for d in J]); I=np.array([Z[d["file"]]/fl for d in J]); LB=np.nanmean(I[:,:,BG],2)
V={"WASP-39b":("W39","WASP-39b"),"WASP-107b":("W107","WASP-107b"),"HD209458b":("H209","HD209458b"),"WASP-80b":("W80","WASP-80b"),"HAT-P-12b":("H12","HAT-P-12b")}
rng=np.random.default_rng(4); res={}
for v,(tag,_) in V.items():
    m=np.load(D+tag+"_meta.npz"); r=m["ramp"].astype(float); n=len(r); a=max(1,int(.2*n)); M=np.full((416,72),np.nan); M[180:330]=(r[n-2]-r[a])/((n-2-a)*float(m["tg"])); M/=fl; L=np.nanmean(M[:,BG],1); Tv=n*float(m["tg"])
    sp=glob.glob(P+f"data/inhouse_reductions/{v}_MIRI_LRS/spectrum/*R100.csv")[0]; R=[l for l in csv.reader(open(sp)) if l and not l[0].startswith("#")]; hd=R[0]; X=np.array([[float(x) if x not in ("",) else np.nan for x in q] for q in R[1:]]) if v!="" else 0
    s3=sorted(glob.glob(P+f"data/inhouse_reductions/{v}_MIRI_LRS/mirimage/Stage3/*/ap5_bg11/*SpecData.h5"))[-1]; h=h5py.File(s3); row=h["x"][:].astype(int); w=h["wave_1d"][:]
    if v=="WASP-39b": print("csv columns",hd)
    print("==",v,"ramp %.1f s"%Tv,"file",sp.split("/")[-1]); out=[]
    for q in X:
        lo,hi,dep=q[2],q[3],q[4]**2
        k=[x for x,ww in zip(row,w) if lo<=ww<hi and 180<=x<330]
        if len(k)<4: continue
        k=np.array(k); l=np.nanmean(L[k]); p=np.nanmean(M[k]-L[k][:,None],0)
        # sky excess profile from the blank skies, per column: e_v/L_v = s(c) - A(c)/(L T)
        x=1/(LB[:,k].mean(1)*T); y=np.nanmean(I[:,k]/LB[:,k][:,:,None],1)-1; W=np.sqrt(np.minimum(T/16,1)); 
        def pred(j): AA=np.column_stack([np.ones(len(j)),x[j]])*W[j,None]; g=np.linalg.lstsq(AA,y[j]*W[j,None],rcond=None)[0]; return g[0]+g[1]/(l*Tv)
        def dil(e): wt=np.clip(p,0,None)/(np.clip(p,0,None)+l); return e[AP].sum()/p[AP].sum(),(wt*e)[AP].sum()/(wt*p)[AP].sum()
        y=np.where(np.isfinite(y),y,np.nanmedian(y)); b=np.array(dil(pred(np.arange(len(J)))*l)); bs=np.array([dil(pred(rng.integers(0,len(J),len(J)))*l) for _ in range(200)]).std(0); out.append((lo,hi,dep,l,p[AP].sum(),*(-1*b*1),*bs))
    o=np.array(out); res[v]=o; sc=1e6 if np.nanmedian(o[:,2])<.5 else 1.
    for z in o: print("%.2f-%.2f depth %.0f sky/px/star(box) %.4f  excess in box %.2f%%  bias box %+.0f+-%.0f  optimal %+.0f+-%.0f ppm"%(z[0],z[1],z[2]*sc,z[3]/z[4],-100*z[5],z[5]*z[2]*sc,z[7]*z[2]*sc,z[6]*z[2]*sc,z[8]*z[2]*sc))
np.savez(B+"five.npz",**res)
