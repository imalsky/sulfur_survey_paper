"""Own ramp fit of the 1281 visit from the uncal files, to swap the linearity table and the first groups.
Variants: A linearity 0032, groups 1..148; B the same without groups 0-3 (RSCD); C CASCADe repository's linearity test01, no groups 0-3; D test02, no groups 0-3; E test02, groups 1..148."""
import numpy as np,os,sys,time,requests
from astropy.io import fits
from multiprocessing import Pool
X='/scratch/imalsky/h12_cascade/'; R='/scratch/imalsky/crds_cache/references/jwst/miri/'
sub=(slice(528,944),slice(0,72))
def lin(p):
    with fits.open(p,memmap=False) as h: c=h['COEFFS'].data[(slice(None),)+sub].astype('f8'); q=h['DQ'].data[sub]; c[:, (q&2)>0]=np.array([0,1,0,0,0])[:,None] if False else c[:, (q&2)>0]; return c
L={'0032':lin(R+'jwst_miri_linearity_0032.fits'),'t1':lin(X+'clin/data/calibration/JWST/jwst_miri_linearity_slitless_test01.fits'),'t2':lin(X+'clin/data/calibration/JWST/jwst_miri_linearity_slitless_test02.fits')}
V={'A':('0032',1),'B':('0032',4),'C':('t1',4),'D':('t2',4),'E':('t2',1)}
def cube(p):
    with fits.open(p,memmap=False) as h: s=h['SCI'].data; return s,h[0].header.get('SUBARRAY')
def refs():
    out={}
    for k in('dark_0084','dark_0096','dark_0102','reset_0073','reset_0080'):
        s,a=cube(f'{R}jwst_miri_{k}.fits'); print(k,a,s.shape,flush=True); out[k]=(s,a)
    return out
def one(a):
    y=a[0].astype('f8'); first=a[1]; r=RS[0 if first else 1]; n=min(r.shape[0],150); y[:n]-=r[:n]
    if n<150: y[n:]-=r[-1]
    res=[]
    for v,(l,g0) in V.items():
        c=L[l]; z=c[4]
        for k in(3,2,1,0): z=z*y+c[k]
        if DK is not None: z=z-DK[0 if first else 1][:150]
        z=z[g0:149]; d=np.diff(z,axis=0); m=np.median(d,0); s=1.4826*np.median(abs(d-m),0)+1e-9; j=np.where(abs(d-m)>6*s,d-m,0); z[1:]-=np.cumsum(j,0)
        N=len(z); x=np.arange(N)-(N-1)/2; w=(abs(x)/x.max())**10+1e-12; w/=w.sum()   # Fixsen weights at high signal, as the pipeline uses for the trace
        x=x-np.sum(w*x); sl=np.tensordot(w*x,z,1)/np.sum(w*x*x); res.append((sl/TG).astype('f4'))
    return np.array(res)
if __name__=='__main__':
    os.makedirs(X+'uncal',exist_ok=True); r=refs()
    rs=[r[k][0] for k in('reset_0080','reset_0073') if 'SLITLESS' in str(r[k][1])][0]; dks=[r[k][0] for k in('dark_0102','dark_0096','dark_0084') if 'SLITLESS' in str(r[k][1]) and r[k][0].shape[-3]>=150]
    RS=np.nan_to_num(rs.astype('f8')); DK=np.nan_to_num(dks[0].astype('f8')) if dks else None; print('reset',RS.shape,'dark',None if DK is None else DK.shape,flush=True)
    out=[]; ts=[]
    for s in range(1,9):
        f=f'jw01281001001_04103_00001-seg00{s}_mirimage_uncal.fits'; p=X+'uncal/'+f; t0=time.time()
        for k in range(5):
            try:
                with requests.get('https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/'+f,stream=True,timeout=90) as q:
                    q.raise_for_status(); o=open(p,'wb'); [o.write(b) for b in q.iter_content(1<<22)]; o.close()
                break
            except Exception as e: print('retry',type(e).__name__); time.sleep(5)
        with fits.open(p,memmap=False) as h:
            TG=h[0].header['TGROUP']; n=h['SCI'].shape[0]; S=h['SCI'].data
            t1=time.time()
            with Pool(8) as pool: a=list(pool.imap(one,((S[i],s==1 and i==0) for i in range(n)),chunksize=1))
        os.remove(p); out.append(np.array(a)); print(s,n,'download',round(t1-t0),'s fit',round(time.time()-t1),'s',flush=True)
    a=np.concatenate(out); np.save(X+'s1_rates.npy',a); print('saved',a.shape); open(X+'s1.done','w').write('ok')
