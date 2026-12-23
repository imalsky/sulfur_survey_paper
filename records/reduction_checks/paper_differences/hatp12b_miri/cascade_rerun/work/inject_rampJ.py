"""The parametric models on the injected visits (inject.py); recovered minus injected (18300 ppm)."""
import sys,json,numpy as np,score as S,fast as f,slit_fit as sf
from lev import lev
W=sf.W; J=json.load(open(W+'/injectJ.json')); z=np.load(W+'/res/F1_0009.npz'); o=np.argsort(z['ldw']); LW,LD=z['ldw'][o],z['ld'][o]; sf.ldc=lambda w:(np.interp(w,LW,LD[:,0]),np.interp(w,LW,LD[:,1]))
import batman
def run(n,rows,models,t0=None,per=None,dt=None):
    v=J.get(n,dict(t0=t0,per=per,dt=dt)); d=np.load(f'{W}/{rows}.npz'); k=np.isfinite(d['wave0009']); w=d['wave0009'][k]; t=d['t']; per=v['per']
    def tm(t,u,t0,dt,rp=.1357,a=0.037*215.032/.679,inc=88.9):
        p=batman.TransitParams();p.t0=t0;p.per=per;p.rp=rp;p.a=a;p.inc=inc;p.ecc=0;p.w=90;p.limb_dark='quadratic';p.u=list(u); return batman.TransitModel(p,t,supersample_factor=5,exp_time=dt/86400).light_curve(p)
    sf.tm=tm; T0=v['t0']-(2400000.5 if t[0]<2e6 else 0); Y=np.array([np.nan_to_num(d['flux'][:,k])@f.weights(w,x-.1,x+.1) for x in S.pw])
    out={}
    for m,c in models:
        cut=6 if c==0 else int(c*len(t)); s=sf.spec(Y,t,v['dt'],T0,cut,m,S.pw); out[m,c]=s
    return out
M=(('ramp',0),('lin',.36),('quad',.36),('lin',0))
if __name__=='__main__':
    for n in J:
        o=run(n,'rows_J_'+n,M)
        for (m,c),s in o.items():
            l,sl,es=lev(S.pw,s[:,0]-18300,s[:,1]); print('%-9s %-4s cut %.2f | 5.2-7 %5.0f+-%3.0f  7-9 %5.0f+-%3.0f  9-10 %5.0f+-%3.0f | slope %5.0f+-%3.0f'%(n,m,c,*l[0],*l[1],*l[2],sl,es)); np.save(f'{W}/res/PJ_{n}_{m}{c}.npy',s)
