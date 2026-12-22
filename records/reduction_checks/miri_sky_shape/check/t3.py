"""T3: transit image. usage t3.py TARGET PREFIX"""
import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
import tomllib,json
t,pre=sys.argv[1:3]
s=star(t); wl=s['wl']; e=np.load(W+'work/eshape.npy')
T=tomllib.load(open('/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline/targets.toml','rb'))[t+'_MIRI_LRS']
print({k:T.get(k) for k in('program','start_trim_s','rp_rs')}); print(open(f'{ROOT}{t}_MIRI_LRS/orbit.json').read()[:900])
BB=[(5,6),(6,7),(7,8),(8,9),(9,10),(8,10),(10,12)]
fs=sorted(glob.glob(W+f'out/{pre}*npz')); L=[]
z0=np.load(fs[0]); g=frame(GAIN/z0['flat'])
for f in fs:
    c=np.load(f)['cube'].astype(float); c=c[:,ROWS][:,:,COLS].transpose(0,2,1)*g
    med=np.nanmedian(c,0); sd=1.4826*np.nanmedian(abs(c-med),0); c=np.where(abs(c-med)>6*sd,np.nan,c)
    c=np.where(np.isfinite(c),c,med)
    L.append(np.stack([np.nansum(c[:,:,(wl>=a)&(wl<b)],2)/((wl>=a)&(wl<b)).sum() for a,b in BB],2))
C=np.concatenate(L); print(C.shape,len(s['time'])); np.savez(W+f'work/{t}_bands.npz',C=C,time=s['time'],wl=wl)
import batman
o=json.load(open(f'{ROOT}{t}_MIRI_LRS/orbit.json'))['detectors']['mirimage']
tm=np.array(s['time'],dtype=float).astype('f8').copy(); tm=tm.view() ; p=batman.TransitParams(); p.t0=o['t0_bmjd']; p.per=T['period']; p.a=o['a_rs']; p.inc=o['inc']; p.rp=o['rp']; p.ecc=0;p.w=90;p.u=[0.05,0.1];p.limb_dark='quadratic'
m=batman.TransitModel(p,tm).light_curve(p); X0=(1-m)/o['rp']**2      # unit-depth transit shape: 'dimming' positive
use=(tm-tm[0])*86400>=T.get('start_trim_s',144); x=tm-tm[0]; tau=1/30.
def fit(Y):
    """per column: base, slope, exp(settling), transit; returns base(out-of-transit at mid) and D"""
    A=np.c_[np.ones(use.sum()),x[use]-x[use].mean(),np.exp(-x[use]/tau),-X0[use]]
    k=np.linalg.lstsq(A,Y[use],rcond=None)[0]; r=Y[use]-A@k; cov=np.linalg.inv(A.T@A); 
    return k[0],k[3],r,cov[3,3]
print('ncol',C.shape[1])
xc=np.arange(49)-np.average(np.arange(20,31),weights=np.nan_to_num(np.nanmean(s['med'][20:31][:,(wl>7)&(wl<9)],1)))
bgm=bgmask()
res={}
for i,(a,b) in enumerate(BB):
    O,D,r,v=fit(C[:,:,i]); Cd=np.cov(r.T)*v      # covariance of D between columns
    ro=(wl>=a)&(wl<b); sky=O[bgm].mean(); O0=O-O[bgm].mean(); D0=D-D[bgm].mean()
    es=np.nanmean(e[:,ro],1)*sky
    P=O0/O0[20:31].sum(); pp=np.gradient(np.gradient(P)); bfe=P*(-pp); bfe-=0      # core -> neighbours
    bf=-np.gradient(np.gradient(P**2))      # charge moved by a flux-dependent spread ~ laplacian of P^2
    M=np.eye(49); M=M-np.outer(np.ones(49),bgm/bgm.sum()); Cd=M@Cd@M.T
    def gls(cols,terms):
        A=np.stack([q[cols] for q in terms],1); Ci=np.linalg.pinv(Cd[np.ix_(cols,cols)]); K=np.linalg.inv(A.T@Ci@A); k=K@A.T@Ci@D0[cols]; q=D0[cols]-A@k; return k,np.sqrt(np.diag(K)),q@Ci@q,len(cols)-len(terms)
    dep=D0[20:31].sum()/O0[20:31].sum()
    out=[]
    al=np.arange(1,48)
    for lab,cols,terms in(('all, no spread',al,[O0,-es]),('all, spread L(P2)',al,[O0,-es,bf*O0[20:31].sum()]),('|dx|>=3',np.array([q for q in al if abs(q-25)>=3]),[O0,-es]),('|dx|>=4',np.array([q for q in al if abs(q-25)>=4]),[O0,-es]),('aperture+4',np.arange(16,35),[O0,-es,bf*O0[20:31].sum()])):
        k,er,ch,nd=gls(cols,terms); out.append(f'{lab}: c={k[1]/k[0]:+.2f}+-{er[1]/k[0]:.2f} d={1e6*k[0]:.0f}+-{1e6*er[0]:.0f} chi2 {ch:.0f}/{nd}'+(f' s={k[2]*1e6:.0f}+-{er[2]*1e6:.0f}' if len(k)>2 else ''))
    print((a,b),'sky %.0f'%sky,'box depth %.0f'%(1e6*dep),'\n   '+'\n   '.join(out))
    res[f'{a}-{b}']=dict(O0=O0,D0=D0,Cd=Cd,es=es,bf=bf)
np.savez(W+f'work/{t}_t3.npz',**{k+'_'+q:v for k,d in res.items() for q,v in d.items()})
