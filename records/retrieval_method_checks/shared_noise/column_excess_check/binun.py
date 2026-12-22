import sys, glob, numpy as np, h5py
from astropy.io import fits
from ext import par, D
v=sys.argv[1]; e,clip=par(v); h=h5py.File(glob.glob(D+v+"/nrcalong/Stage3/**/*SpecData.h5",recursive=True)[0]); t=h['time'][:]-e['time_offset']
keep=np.ones(len(t),bool)
for a,b in clip: keep[a:b]=False
idx=np.flatnonzero(keep); z=np.load(f"d_{v}.npz"); n=int(z['n']); N=len(z['T']); binof=np.full(len(t),-1); binof[idx[:N*n]]=np.repeat(np.arange(N),n)
i0=0; buf={}; out=None; left=np.bincount(binof[binof>=0],minlength=N)
for f in sorted(glob.glob(D+v+"/uncal/*uncal.fits")):
    a=fits.getdata(f,'SCI')
    b=binof[i0:i0+len(a)]
    if out is None: out=np.empty((N,a.shape[1],a.shape[2],2048),np.float32); print(v,len(t),a.shape,flush=True)
    for k in np.unique(b[b>=0]):
        buf.setdefault(k,[]).append(a[b==k].astype(np.float32))
        if sum(map(len,buf[k]))==n:
            q=np.concatenate(buf.pop(k)); m=np.median(q,0); s=1.4826*np.median(abs(q-m),0)+1
            g=abs(q-m)<6*s; g&=g.all(1,keepdims=True) ; out[k]=np.where(g,q,0).sum(0)/np.maximum(g.sum(0),1)
    i0+=len(a); print(f[-30:],i0,len(buf),flush=True)
assert i0==len(t) and not buf
np.save(f"cube_{v}.npy",out)
