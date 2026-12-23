from rows import *
import sys
# rows behind the odd bins, and masked pixels / steps
for v,bs in (('WASP-80b',(10,11,12)),('WASP-107b',(6,7))):
    o=load(v); z=np.load('rows_'+v+'.npz'); W=z['W'];X=z['X']; m=int(round(600/(np.median(np.diff(o.t))*86400))); o1=load(v,1); B,s,R=low(o1,z['Y'],o1.n//m); f=h5py.File(glob.glob(T+v+'_MIRI_LRS/mirimage/Stage3/S3_*/ap*/*SpecData.h5')[0])
    d,e=run(o1,z['Y'],WH); Z=d[1:]/e[1:]
    for b in bs:
        g=np.where((W>=5+.25*b)&(W<5.25+.25*b))[0]; print(v,'bin',b)
        for i in g: print('  row',X[i],'excess %.1f'%((B[:,i]**2).sum()/(len(B)-5)/s[i]**2),'fake z',Z[:,i].round(1),'| 10-min resid/sigma',(B[:,i]/s[i]).round(0).astype(int))
