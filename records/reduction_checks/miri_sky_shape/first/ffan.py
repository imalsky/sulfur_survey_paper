import glob,numpy as np,collections; from astropy.io import fits
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/"; c=np.arange(72); ref=np.arange(330,375); g=collections.defaultdict(list)
for f in sorted(glob.glob(B+"ff/*rate.fits")):
    with fits.open(f,memmap=False) as h: I=h["SCI"].data.astype(float); q=h["DQ"].data; H=h[0].header
    I[(q&1)>0]=np.nan
    if I.shape!=(416,72): print("shape",f[-40:],I.shape); continue
    p=np.nanmedian(I[ref],0); p=p-np.nanmedian(p[8:68]); k=int(np.nanargmax(p[8:70]))+8; s=slice(max(k-3,0),k+4); w=np.clip(p[s],0,None); cen=np.nansum(w*c[s])/np.nansum(w)
    g[f.split("/")[-1][:16]].append((H.get("TARGPROP"),H.get("NGROUPS"),H.get("NINTS"),cen,p[k]))
for k,v in g.items(): print(k,v[0][:3],len(v),"centroids",np.round(sorted(x[3] for x in v),1).tolist(),"peak",np.round(np.median([x[4] for x in v]),0))
