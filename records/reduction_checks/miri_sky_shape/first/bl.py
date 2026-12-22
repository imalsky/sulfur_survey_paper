import json,numpy as np; from astropy.io import fits
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/blank/"; c=np.arange(72); BG=((c>=11)&(c<25))|((c>=48)&(c<61)); AP=abs(c-36)<=5; L=(c>=11)&(c<25); R=(c>=48)&(c<61)
BANDS=[(222,242),(242,262),(262,290),(290,320),(320,380)]; J=sorted(json.load(open(B+"list.json")),key=lambda d:d["t"]); fl=fits.getdata("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_flat_0789.fits",1).astype(float); rng=np.random.default_rng(1); out={}
def ex(I,flat=False):
    r=[]
    I=I/fl if flat else I
    for a,b in BANDS:
        q=I[a:b]; s=np.nanmean(q[:,BG],1); r.append(np.nanmean(q[:,AP]/s[:,None])-1)
    return 100*np.array(r)
print("%-22s %6s %6s %7s | box excess over side level, %%, no flat, rows"%("target","exp","dt(d)","side260"),BANDS,"| flat | n")
for d in J:
    with fits.open(B+d["file"],memmap=False) as h: x=h["SCI"].data.astype(float); q=h["DQ"].data
    if x.shape[2]!=72: print("skip",d["target"],x.shape); continue
    d["tint"]=d["exp"]/len(x); x[(q&1)>0]=np.nan; n=len(x); md=np.nanmedian(x,0) if n>=5 else None
    if n>=5: s=1.4826*np.nanmedian(abs(x-md),0); x[abs(x-md)>5*s]=np.nan
    I=np.nanmean(x,0)
    # spatial cleaning along rows: ratio to column-neighbour
    rl=np.nanmedian(I[:,BG],1); z=I/rl[:,None]; med=np.array([np.nanmedian(z[max(0,r-15):r+16],0) for r in range(416)]); bad=abs(z-med)>.12; I=np.where(bad,np.nan,I)
    e=ex(I); ef=ex(I,True); m=np.isfinite(I)
    # noise: half splits by integration if n>=4, else row bootstrap
    er=[]
    for a,b in BANDS:
        p=np.nanmean(I[a:b][:,AP],1)/np.nanmean(I[a:b][:,BG],1)-1; er.append(100*np.nanstd(p)/np.sqrt(b-a))
    st=d["star"]; dt=-st[0][0] if st else np.nan; out[d["file"]]=I.astype(np.float32); d.update(e=e.tolist(),ef=ef.tolist(),er=er,side=[float(np.nanmean(I[a:b][:,BG])) for a,b in BANDS],n=n)
    print("%-22s %6.0f %6.2f %7.1f |"%(d["target"][:22],d["exp"],dt,d["side"][1])," ".join("%6.2f(%.2f)"%k for k in zip(e,er)),"|"," ".join("%6.2f"%k for k in ef),"|",n)
J=[d for d in J if "e" in d]
np.savez(B+"mean.npz",**out); json.dump(J,open(B+"res.json","w"))
E=np.array([d["e"] for d in J]); V=np.array([d["er"] for d in J]); W=1/(V**2+.05**2); print("weighted mean",np.round((E*W).sum(0)/W.sum(0),3),"scatter",np.round(np.sqrt((W*(E-(E*W).sum(0)/W.sum(0))**2).sum(0)/W.sum(0)),3))
