import glob, sys, numpy as np, h5py
Z=sys.argv[1]
for f in sorted(glob.glob(Z+'/ExtendedFigure1*/*.npy')):
    a=np.load(f,allow_pickle=False); print(f.split('/')[-1],a.shape,a.dtype,np.isfinite(a).mean(),np.nanpercentile(a,[1,50,99]))
def show(n,o):
    print('  ',n,getattr(o,'shape',''),getattr(o,'dtype',''),dict(o.attrs) if len(o.attrs)<8 else len(o.attrs))
for f in sorted(glob.glob(Z+'/Figure1*/*.h5')+glob.glob(Z+'/Figure2*/spectra/*.h5')):
    print(f.split('/')[-1])
    with h5py.File(f) as h: h.visititems(show)
