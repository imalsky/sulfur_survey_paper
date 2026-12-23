# leftover label shift against the stellar model, order 1, every corrected SOSS visit, same windows
from e import *
import json
from scipy.ndimage import gaussian_filter1d as gf
st=np.load('/home/imalsky/VULCAN_Project/vulcan-retrieval/data/stellar/phoenix_bt_settl_m00.npz');gr=np.arange(.6,2.95,1e-4);sc=np.arange(-4,4.001,.02);hp=lambda y:np.log(y)-gf(np.log(y),12);rng=np.random.default_rng(2)
WIN=((.87,1.0),(1.0,1.2),(1.2,1.35),(1.42,1.6),(1.6,1.78),(1.95,2.15),(2.15,2.3),(2.3,2.45),(2.45,2.6),(2.3,2.6));print('window',WIN)
for n,T_,lg in (('WASP-39b',5485,4.45),('WASP-96b',5540,4.42),('WASP-107b',4425,4.63),('WASP-166b',6050,4.34),('TOI-1130b',4360,4.55)):
    f=glob.glob(S+n+'_SOSS/order1/Stage3/*/*/*SpecData.h5');src='tree'
    if not f: f=glob.glob(O+n+'_SOSS/order1/Stage3/*/*/*SpecData.h5');src='installed'
    with h5py.File(sorted(f)[-1]) as z: w=z['wave_1d'][:].astype(float);y=z['optspec'][20:70];m=z['optmask'][20:70]!=0
    y=np.where(m,np.nan,y).reshape(50,-1);b=np.nanmedian(y,0);g_=np.isfinite(b)&(b>0);w=w[g_];Y=np.clip(hp(b[g_]),-.05,.05)
    i,j=np.argmin(abs(st['teff_k']-T_)),np.argmin(abs(st['logg']-lg));md=gf(np.interp(gr,st['wl_um'],st['flux'][i,j]),8.);M=np.array([np.clip(hp(np.interp(w+x*1e-3,gr,md)),-.05,.05) for x in sc]);o=[]
    def xc(q): a=Y[q]-Y[q].mean();c=M[:,q]-M[:,q].mean(1)[:,None];return c@a/np.sqrt((c*c).sum(1)*(a@a))
    for x0,x1 in WIN:
        q=np.flatnonzero((w>x0)&(w<x1));r=xc(q);bl=np.array_split(q,max(len(q)//20,3));e=np.std([sc[np.argmax(xc(np.concatenate([bl[u] for u in rng.integers(0,len(bl),len(bl))])))] for _ in range(100)]);o.append('%+.2f+-%.2f r%.2f'%(sc[np.argmax(r)],e,r.max()))
    print('%-10s %s %d K files %d label at column 1000: %.5f |'%(n,src,st['teff_k'][i],len(f),np.interp(1000,np.arange(len(w)),w)),' | '.join(o))
