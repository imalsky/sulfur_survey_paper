"""mk.py ARM : write modified copies of the Stage 2 calints of s12 into ARM's Stage2 folder. Shape s(row, col) = sky / side mean - 1, running mean over 21 rows after a clip."""
import sys,glob,os,shutil,json,numpy as np; from astropy.io import fits
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/"; T="WASP-39b_MIRI_LRS"; arm=sys.argv[1]; c=np.arange(72); BG=((c>=11)&(c<25))|((c>=48)&(c<61)); AP=abs(c-36)<=5
S2=sorted(glob.glob(B+f"s12/data/inhouse_reductions/{T}/mirimage/Stage2/S2_*/*calints.fits")) ; sk=sorted(glob.glob(B+f"sky/data/inhouse_reductions/{T}/mirimage/Stage2/S2_*/*calints.fits"))
S2=S2 or sorted(glob.glob(B+f"s12/data/inhouse_reductions/{T}/mirimage/Stage2/S2_*/*/*calints.fits")); sk=sk or sorted(glob.glob(B+f"sky/data/inhouse_reductions/{T}/mirimage/Stage2/S2_*/*/*calints.fits")); assert len(S2)==9 and len(sk)==1,(len(S2),len(sk))
fl=fits.getdata("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_flat_0789.fits",1).astype(float)
def shape(I):
    z=I/np.nanmean(I[:,BG],1)[:,None]-1; o=np.full(z.shape,np.nan)
    for r in range(z.shape[0]):
        w=z[max(0,r-10):r+11]; m=np.nanmedian(w,0); d=abs(w-m); w=np.where(d>4*1.4826*np.nanmedian(d,0),np.nan,w); o[r]=np.nanmean(w,0)
    return np.where(np.isfinite(o),o,0)
def obs2(k=None):
    with fits.open(sk[0],memmap=False) as h: x=h["SCI"].data.astype(float); q=h["DQ"].data
    x[(q&1)>0]=np.nan; md=np.nanmedian(x,0); s=1.4826*np.nanmedian(abs(x-md),0); x[abs(x-md)>5*s]=np.nan; return np.nanmean(x if k is None else x[k],0)
def others():
    J=json.load(open(B+"blank/res.json")); Z=np.load(B+"blank/mean.npz"); return np.nanmean([Z[d["file"]]/np.nanmean(Z[d["file"]][:,BG],1)[:,None] for d in J if d["tint"]>8 and "KELT" not in d["target"] and d["target"]!="WASP-39"],0)/fl
G=fl if arm in ("d","db") else np.ones_like(fl)
s=None
if arm in ("b","c"): s=shape(obs2())
if arm=="b2": s=shape(others())
if arm=="db": s=shape(obs2()*fl)
# mean image of the visit for the side level (and arm c's scale)
acc=[]
for f in S2:
    with fits.open(f,memmap=False) as h: x=h["SCI"].data.astype(float); q=h["DQ"].data; x[(q&1)>0]=np.nan; acc.append((np.nanmean(x,0),len(x)))
M=np.average([a for a,_ in acc],axis=0,weights=[n for _,n in acc])*G; L=np.nanmedian(np.stack([M[:,k] for k in np.where(BG)[0]]),0) if False else np.nanmean(M[:,BG],1)
k=np.ones(416)
if arm=="c":
    FR=((c>=9)&(c<=24))|((c>=48)&(c<=62)); out=[]
    for a in range(140,394,14):
        z=np.nanmean(M[a:a+14]/L[a:a+14,None],0); sm=s[a:a+14].mean(0); r=abs(c-36.); A=np.column_stack([np.ones(72),sm,(12/r.clip(1))**2])[FR]; y=z[FR]; g=np.isfinite(y); q=np.linalg.lstsq(A[g],y[g],rcond=None)[0]; e=np.sqrt((y[g]-A[g]@q).var(ddof=3)*np.linalg.inv(A[g].T@A[g])[1,1]); k[a:a+14]=q[1]; out.append((a,round(q[1],2),round(e,2)))
    print("arm c scale by row block (start, k, err):",out)
sub=np.zeros((416,72)) if s is None else (k*L)[:,None]*s
if s is not None:
    F=np.nansum((M-L[:,None])[:,AP],1); 
    for a,b in ((222,242),(242,262),(262,290),(290,320),(320,380)): print(arm,"rows",a,b-1,"subtracted light in the box, pct of the star: %.2f"%(100*np.nansum(sub[a:b][:,AP])/np.nansum(F[a:b])))
    np.savez(B+f"shape_{arm}.npz",s=s,L=L,k=k,M=M)
d=B+f"{arm}/data/inhouse_reductions/{T}/mirimage/Stage2/"+os.path.basename(S2[0].split("/Stage2/")[1].split("/")[0]); os.makedirs(d,exist_ok=True)
for f in S2:
    o=d+"/"+os.path.basename(f)
    if arm=="a": os.symlink(f,o); continue
    with fits.open(f,memmap=False) as h:
        h["SCI"].data=(h["SCI"].data*G-sub).astype(np.float32); 
        if arm in ("d","db"): h["ERR"].data=(h["ERR"].data*G).astype(np.float32)
        h.writeto(o+".tmp",overwrite=True); os.replace(o+".tmp",o)
