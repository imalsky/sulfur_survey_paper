import numpy as np,h5py,glob
from astropy.io import fits
for t,(a,b) in (('HD189733b_F322W2',(1894,2044)),('HD209458b_F444W',(4,600))):
    p,r,n=[np.load(f'pre_{t}_{k}.npy') for k in ('product','record','none')];dq=np.load(f'dq_{t}.npy')
    e=[np.load(f'err_{t}_{k}.npy') for k in ('product','record','none')];print(t,'shape',p.shape,p.dtype,r.dtype,n.dtype,'err,var unchanged',all(np.array_equal(e[0],x,equal_nan=True) for x in e[1:]))
    raw=np.concatenate([fits.getdata(f,'SCI') for f in sorted(glob.glob(f'prod_prep/{t}/nrcalong/Stage2/*/*calints.fits'))]);print(' untouched frames equal the Stage 2 files (no flip, no trim)',np.array_equal(raw.astype(n.dtype),n,equal_nan=True))
    ok=np.isfinite(p);print(' NaN pattern same',np.array_equal(ok,np.isfinite(r)),np.array_equal(ok,np.isfinite(n)),'| max |product-record| %.3g DN/s'%np.nanmax(abs(p-r)))
    u=np.where((dq[:,:,a:b]&1)==0,n[:,:,a:b],np.nan).astype(float);fin=np.isfinite(u)
    L=np.array([[np.median(u[i,j][fin[i,j]]) if fin[i,j].any() else 0 for j in range(p.shape[1])] for i in range(p.shape[0])])
    print(' product = raw - my own level: max diff %.3g'%np.nanmax(abs(n-L[:,:,None]-p)),'| rows with no good unlit pixel',np.unique(np.argwhere(np.logical_not(fin.any(2)))[:,1]).tolist(),'| fewest good pixels in rows 5-63',int(fin.sum(2)[:,5:64].min()),'of',b-a)
    col=np.nanmedian(np.where((dq&1)==0,n,np.nan),0);tr=int(np.nanargmax(np.nanmedian(col[:,800:1600],1)))
    print(' level rms %.3f DN/s'%L[:,5:].std(),'brightest row',tr,'trace minus rows 15-22 below, by column block',[(c,round(float(np.nanmedian(col[tr,c:c+100])-np.nanmedian(col[max(tr-22,5):tr-15,c:c+100])),1)) for c in range(4,2044,170)],'unlit',round(float(np.nanmedian(col[tr,a:b])-np.nanmedian(col[max(tr-22,5):tr-15,a:b])),3))
    S={k:h5py.File(glob.glob(f'prod_{k}/{t}/nrcalong/Stage3/S3_*/ap*/*SpecData.h5')[0]) for k in ('product','record','none')}
    for v in ('optspec','stdspec','skylev','opterr','centroid_y'):
        P,Q,N=[S[k][v][()].astype(float) for k in ('product','record','none')];print('  ',v,P.shape,'max |product/record-1| %.2g; rms(product/none-1) %.2g'%(np.nanmax(abs(P/Q-1)),np.nanstd(P/N-1)))
    print('  x',S['product']['x'][0],S['product']['x'][-1],'time same',np.array_equal(S['product']['time'][()],S['none']['time'][()]),'optmask diff',int((S['product']['optmask'][()]!=S['record']['optmask'][()]).sum()))
