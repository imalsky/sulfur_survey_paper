"""Star HD163466 stepped over the slitless columns (3 epochs): star flux in a box that follows it, against column, compared with the blank-sky shape folded with the same star profile. slope 1: the pixels under the trace respond more (flat error); slope 0: extra light."""
import glob,json,numpy as np; from astropy.io import fits
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/"; c=np.arange(72); ref=np.arange(330,375); BANDS=[(222,242),(242,262),(262,290),(290,320),(320,380)]; fl=fits.getdata("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_flat_0789.fits",1).astype(float)
J=json.load(open(B+"blank/res.json")); Z=np.load(B+"blank/mean.npz"); K=[d["file"] for d in J if d["tint"]>8 and "KELT" not in d["target"]]; BG=((c>=11)&(c<25))|((c>=48)&(c<61)); hw=5
EP=(("2022-06",["jw01042005001_03"]),("2022-07",["jw01528002001_06"]),("2023-02",["jw01528004001_05"]),("2024-03",["jw04490002001_03"]))
print("sky files",len(K)); allr={}
for flat in (0,1):
  G=fl if flat else 1.
  for ep,pre in EP:
    fs=[f for f in sorted(glob.glob(B+"ff/*rate.fits")) if any(p in f for p in pre)]; F=[];C=[]; 
    for f in fs:
        with fits.open(f,memmap=False) as h: I=h["SCI"].data.astype(float); q=h["DQ"].data
        I[(q&1)>0]=np.nan; I=I/G; p=np.nanmedian(I[ref],0); p=p-np.nanmedian(p[8:68]); k=int(np.nanargmax(p[8:70]))+8; s=slice(k-3,k+4); w=np.clip(p[s],0,None); cen=np.nansum(w*c[s])/np.nansum(w)
        if not 16<=cen<=56: continue
        r=[]
        for a,b in BANDS:
            y=I[a:b]; off=(abs(c-cen)>13)&(c>=8)&(c<68); m=np.nanmedian(y/np.nanmedian(y,1)[:,None],0); prof=np.nanmean(y,0)-np.nanmean(y[:,off]); lo,hi=cen-hw-.5,cen+hw+.5
            wt=np.clip(np.minimum(c+.5,hi)-np.maximum(c-.5,lo),0,1); r.append((np.nansum(prof*wt),prof*wt))
        F.append([x[0] for x in r]); C.append((cen,[x[1] for x in r]))
    F=np.array(F); cen=np.array([x[0] for x in C]); o=np.argsort(cen)
    line="%s %s n %d"%("flat" if flat else "none",ep,len(cen))
    for i,(a,b) in enumerate(BANDS):
        S=np.array([np.nanmean(Z[k][a:b]/G[a:b] if flat else Z[k][a:b],0)/np.nanmean((Z[k][a:b]/G[a:b] if flat else Z[k][a:b])[:,BG]) for k in K]); sh=np.nanmean(S,0)-1
        pr=np.nanmean([x[1][i]/F[j,i] for j,x in enumerate(C) if 30<x[0]<42],0) if False else None
        X=np.array([np.nansum(np.clip(x[1][i],0,None)/np.nansum(np.clip(x[1][i],0,None))*sh) for x in C]); y=F[:,i]/np.median(F[:,i])-1; t=np.arange(len(y))/len(y); 
        ok=abs(y)<.05; A=np.column_stack([X,np.ones(len(X))])[ok]; q,*_=np.linalg.lstsq(A,y[ok],rcond=None); res=y[ok]-A@q; nb=max(1,ok.sum()/3); er=np.sqrt(res.var(ddof=2)*np.linalg.inv(A.T@A)[0,0]*(3 if len(y)>40 else 1.5))
        mid=(cen>=33)&(cen<=39)&ok; sd=(((cen>=16)&(cen<=22))|((cen>=50)&(cen<=56)))&ok; d=100*(y[mid].mean()-y[sd].mean()); de=100*np.hypot(y[mid].std()/mid.sum()**.5,y[sd].std()/sd.sum()**.5); dx=100*(X[mid].mean()-X[sd].mean())
        line+=" | %d-%d slope %.2f(%.2f) star mid-side %+.2f(%.2f)%% sky %+.2f%%"%(a,b-1,q[0],er,d,de,dx); allr[flat,ep,i]=(cen,y,X)
    print(line)
import pickle; pickle.dump(allr,open(B+"resp.pkl","wb"))
for i in (1,2):
    cen,y,X=allr[0,"2024-03",i]; o=np.argsort(cen); print("2024 band",BANDS[i],"col, star %, sky %:",[(round(cen[j]),round(100*y[j],2),round(100*X[j],2)) for j in o])
