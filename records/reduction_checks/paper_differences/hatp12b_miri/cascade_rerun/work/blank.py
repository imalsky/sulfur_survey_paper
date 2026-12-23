"""Transit-free slitless MIRI LRS visits (rocky-planet eclipses, pre-eclipse parts of WASP-17 and HAT-P-26): rateints -> row spectra with one recipe
(sky = row median of cols 12-19 and 52-59 per integration, 9-px-equivalent box of half width 4 about a cubic trace, pixel time-outliers replaced), binned to ~24 s. blank.py NAME ..."""
import numpy as np,json,os,sys,requests,time
from astropy.io import fits
from scipy.ndimage import median_filter
W='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work/'; X='/scratch/imalsky/h12_cascade/blank/'; os.makedirs(X,exist_ok=True)
L=json.load(open(W+'blank_files.json')); cols=np.arange(72); wm=np.load(W+'wavemaps.npz')
def get(f):
    p=X+f; u='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/'+f
    for k in range(5):
        try:
            with requests.get(u,stream=True,timeout=90) as r:
                r.raise_for_status()
                with open(p,'wb') as o:
                    for b in r.iter_content(1<<22): o.write(b)
            return p
        except Exception as e: print('retry',f,type(e).__name__); time.sleep(5)
    raise SystemExit('download failed '+f)
def trace(med):
    rows=np.arange(140,392); c=np.full(416,36.)
    for k in range(4):
        for r in rows:
            w=np.clip(6.5-abs(cols-c[r]),0,1); p=np.nan_to_num(med[r])*w; c[r]=np.sum(p*cols)/np.sum(p)
        q=np.polyfit(rows,c[rows],3,w=np.sqrt(np.clip(np.nanmax(med[rows],1),1,None))); c=np.polyval(q,np.arange(416))
    return c
for name in sys.argv[1:]:
    out=dict(f=[],t=[],pos=[],wid=[],sky=[]); c=None; bad=None
    for f in L[name]:
        p=get(f)
        with fits.open(p,memmap=False) as h:
            C=h['SCI'].data.astype('f4'); D=(h['DQ'].data&1)>0; it=h['INT_TIMES'].data; t=it['int_mid_BJD_TDB'].astype(float); H=h[0].header
        os.remove(p); C[D]=np.nan
        s=np.nanmedian(np.concatenate([C[:,:,12:20],C[:,:,52:60]],2),2); C-=s[:,:,None]; med=np.nanmedian(C,0)
        if c is None: c=trace(med); bad=np.isnan(med); print(name,H.get('TARGNAME') or H.get('TARGPROP'),'groups',H['NGROUPS'],'ints',H['NINTS'],'peak DN/s',np.nanmax(med).round(0),'ctx',H['CRDS_CTX'],H['CAL_VER'],flush=True)
        for r in range(135,392):
            a=slice(int(c[r])-8,int(c[r])+10); q=C[:,r,a]; m=median_filter(np.where(np.isfinite(q),q,np.nan_to_num(med[r,a])),size=(15,1),mode='nearest'); d=q-m; sg=1.4826*np.nanmedian(abs(d),0); b=np.logical_not(abs(d)<5*sg); q[b]=m[b]; C[:,r,a]=q
        for r,k in zip(*np.where(np.isnan(med))):
            if 135<=r<392 and abs(k-c[r])<8: C[:,r,k]=.5*(np.nan_to_num(C[:,r-1,k])+np.nan_to_num(C[:,r+1,k]))
        box=np.array([np.clip(4.5-abs(cols-c[r]),0,1) for r in range(416)]); out['f'].append(np.einsum('irc,rc->ir',np.nan_to_num(C),box)); out['t'].append(t); out['sky'].append(s)
        k=np.arange(29,44); pr=np.nansum(C[:,286:383][:,:,k],1); m=(pr*k).sum(1)/pr.sum(1); out['pos'].append(m); out['wid'].append(np.sqrt(np.clip((pr*(k-m[:,None])**2).sum(1)/pr.sum(1),0,None)))
        del C
    o={k:np.concatenate(v) for k,v in out.items()}; dt=np.median(np.diff(o['t']))*86400; n=max(1,int(round(24.15/dt)))
    N=len(o['t'])//n; o={k:v[:N*n].reshape(N,n,*v.shape[1:]).mean(1) for k,v in o.items()}
    np.savez(W+f'blank_{name}.npz',**o,wave0009=wm['w0009'][:,36],trace=c,dt=dt*n)
    wl=o['f'][:,143:385].sum(1); print(name,'bins',N,'of',round(dt*n,1),'s, hours',round((o['t'][-1]-o['t'][0])*24,2),'white rel. to end:',(np.array([x.mean() for x in np.array_split(wl,10)])/wl[-60:].mean()).round(5),flush=True)
