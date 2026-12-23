# common library: linearised transit fit, r1 marginalised on a grid. y = T*(c0+c1 t+r0 e^-r1t); T linear in rp about rp0
import h5py,glob,json,numpy as np,batman,re,pandas as pd
R='/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/'
VIS={'WASP-107b':(5.7214875,250,True),'WASP-39b':(4.0552941,9,True),'WASP-80b':(3.06785234,800,True),'HAT-P-12b':(3.2130598,6,True),'HD209458b':(3.52474859,10000,False)}
class V: pass
def load(t,var='pub'):
    v=V();b=R+t+'_MIRI_LRS/mirimage/';v.t=t;v.per,_,v.ramp=VIS[t]
    o=json.load(open(R+t+'_MIRI_LRS/orbit.json'));v.o=o['detectors']['mirimage']
    with h5py.File(glob.glob(b+'Stage3/*/*/*SpecData.h5')[0]) as h: v.x=h['x'][:];v.w=h['wave_1d'][:].astype(float);v.f=h['optspec'][:];v.fe=h['opterr'][:];v.m3=h['optmask'][:]!=0;v.tm=h['time'][:].astype(np.float64)
    with h5py.File(glob.glob(b+f'Stage4_{var}/*/*/*SpecData.h5')[0]) as h: v.m4=h['optmask'][:]!=0
    with h5py.File(glob.glob(b+f'Stage4_{var}/*/*/*LCData.h5')[0]) as h: v.lo=h['wave_low'][:];v.hi=h['wave_hi'][:];v.ld=h['exotic-ld_quad'][:];v.lc=h['data'][:];v.lce=h['err'][:];v.lcm=h['mask'][:]!=0
    e=open(sorted(glob.glob(R+t+f'_MIRI_LRS/ecf/mirimage/s5_{var}/**/*.ecf',recursive=True))[0]).read()
    v.clip=eval(re.search(r'manual_clip\s+(\[\[.*?\]\])',e)[1]);v.use=np.ones(len(v.tm),bool)
    for a,c in v.clip: v.use[a:c]=False
    v.rows=[];
    for a,c in zip(v.lo,v.hi): W=v.w.astype(np.float32);q=(W>=np.float32(a))&(W<np.float32(c));v.rows.append(np.flatnonzero(q))
    return v
def shape(v,tt,ld,dt=0.,rp0=None):
    p=batman.TransitParams();p.t0=v.o['t0_bmjd']+dt;p.per=v.per;p.a=v.o['a_rs'];p.inc=v.o['inc'];p.ecc=0.;p.w=90.;p.u=list(map(float,ld));p.limb_dark='quadratic';rp0=rp0 or v.o['rp'];p.rp=rp0
    m=batman.TransitModel(p,tt);T=m.light_curve(p);h=1e-4;d2=(rp0+h)**2;p.rp=rp0+h;return T,(m.light_curve(p)-T)/(d2-rp0**2)   # T, dT/d(depth)
R1=np.geomspace(5,100,40)
def fit(tt,y,T,D,ramp=True,extra=None,b0=None):
    """y (n,) normalised. Returns depth change, sigma (white, scaled), extra param results. Flat prior on r1 on grid."""
    x=(tt-tt.mean());tau=tt-tt[0];n=len(y);res=[]
    for r in (R1 if ramp else [None]):
        A=[T,T*x]+([T*np.exp(-r*tau)] if ramp else [])+[D]+([] if extra is None else [extra]);A=np.stack(A,1)
        N=np.linalg.inv(A.T@A);c=N@(A.T@y);chi=np.sum((y-A@c)**2);k=3 if ramp else 2;res.append((chi,c[k],N[k,k],*((c[k+1],N[k+1,k+1]) if extra is not None else ()),r or 0,*c[:k]))
    q=np.array(res);s2=q[:,0].min()/(n-A.shape[1]-ramp);L=-.5*(q[:,0]-q[:,0].min())/s2
    if ramp: L=L+np.log(q[:,5 if extra is not None else 3])   # flat in r1 on a log grid
    P=np.exp(L-L.max());P/=P.sum();out={}
    def ms(i,j): m=P@q[:,i];return m,np.sqrt(P@(q[:,j]*s2+(q[:,i]-m)**2))
    out['d'],out['e']=ms(1,2);out['s']=np.sqrt(s2)
    if extra is not None: out['d2'],out['e2']=ms(3,4)
    i=int(np.argmin(q[:,0]));out['r1']=q[i,5 if extra is not None else 3];out['best']=q[i];return out
def bincurve(v,cols,extra_mask=None):
    """sum of Stage 3 rows, masked samples filled with row mean x common trend"""
    y=v.f[:,cols].astype(float).copy();mk=v.m3[:,cols]|np.logical_not(np.isfinite(y));y[mk]=np.nan;med=np.nanmedian(y,0);tr=np.nanmedian(y/med,1)[:,None];y=np.where(np.isnan(y),med*tr,y);return y.sum(1)
def clip(y,k=5):
    r=y-pd.Series(y).rolling(41,center=True,min_periods=1).median().values;s=1.4826*np.median(abs(r));return abs(r)<k*s
