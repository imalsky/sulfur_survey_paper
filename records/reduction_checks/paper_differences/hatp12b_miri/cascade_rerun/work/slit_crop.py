"""Slit visit: cut-outs (rows 0-399, cols 285-364) of every integration of the MAST rateints by HTTP ranges -> X/slit/crop.npz"""
import numpy as np,io,time,urllib.request,requests,sys
from astropy.io import fits
from concurrent.futures import ThreadPoolExecutor
X='/scratch/imalsky/h12_cascade/slit/'; U='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/jw06219001001_04103_00001-seg%03d_mirimage_rateints.fits'
R,C0,C1=400,285,365
def get(u,a,n):
    for k in range(6):
        try:
            r=requests.get(u,headers={'Range':f'bytes={a}-{a+n-1}'},timeout=90)
            if r.status_code==206 and len(r.content)==n: return r.content
        except requests.RequestException as e: pass
        time.sleep(3*(k+1))
    raise SystemExit(f'failed {u} {a}')
def head(s):
    b=get(U%s,0,2880*80); f=io.BytesIO(b); off=0; hs=[]
    while len(hs)<2:
        i=off
        while True:
            blk=b[i:i+2880]; i+=2880
            if any(blk[j:j+8]==b'END     ' for j in range(0,2880,80)): break
        hd=fits.Header.fromstring(b[off:i].decode('ascii')); hs.append((hd,i)); off=i
    return hs[1]
out=[]
with ThreadPoolExecutor(8) as ex:
    H=list(ex.map(head,range(1,23)))
    jobs=[]
    for s,(hd,o) in enumerate(H,1):
        assert (hd['NAXIS1'],hd['NAXIS2'])==(1032,1024),hd
        for k in range(hd['NAXIS3']): jobs.append((U%s,o+k*1032*1024*4,R*1032*4))
    print(len(jobs),'integrations',flush=True); t=time.time()
    for i,b in enumerate(ex.map(lambda j:np.frombuffer(get(*j),'>f4').reshape(R,1032)[:,C0:C1].astype('f4'),jobs)):
        out.append(b)
        if i%100==0: print(i,round(time.time()-t),flush=True)
np.save(X+'crop.npy',np.array(out)); open(X+'crop.done','w').write('ok'); print('done')
