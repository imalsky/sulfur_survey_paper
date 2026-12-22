"""T2: F_box(lam) = A*F_W80(lam)*(lam/8)^p + c*sum_ap(e)*sky. c fitted over lo..hi um in 0.5 um bins (scatter-weighted)."""
import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
LONG=['jw01053009001','jw02783002001','jw03548005001','jw02961002001','jw07487011001','jw07487008001','jw09033005001','jw09033006001']
m=bgmask(); ref=star('WASP-80b'); wl=ref['wl']
def fr(p): z=np.load(p); return frame(z['mean']*GAIN/z['flat'])
def shape(tag): a=fr(glob.glob(W+f'out/{tag}*npz')[0]); b,_=clipmean(a,m); return a/b-1
SH={q:shape(q) for q in LONG}
eb=np.arange(5,12.51,.5); eb=eb[eb<=12.0]
def binned(y): return np.array([np.nanmean(y[(wl>=a)&(wl<b)]) for a,b in zip(eb[:-1],eb[1:])])
R=binned(ref['std']/4.61)
REFX=None
def run(name,box,sky,skip=''):
    e=np.nanmean([v for q,v in SH.items() if q[:7]!=skip],0); X=binned(np.nansum(e[20:31],0)*sky); y=binned(box); x=(eb[1:]+eb[:-1])/2
    XR=binned(np.nansum(e[20:31],0)*ref['sky']/4.61)
    from scipy.optimize import least_squares
    for lo in (5,6):
        u=x>lo
        f=lambda q:((q[0]*(R-q[2]*XR)*(x/8)**q[1]+q[2]*X-y)/(np.maximum(y,1)*.01+.01*X+.3))[u]
        k0=np.median(y/R); s=least_squares(f,[k0,0,.5],x_scale=[k0,.1,1]); J=np.linalg.pinv(s.jac.T@s.jac,rcond=1e-30)*max(1,2*s.cost/(u.sum()-3)); 
        f0=lambda q:f([q[0],q[1],0]); s0=least_squares(f0,[k0,0],x_scale=[k0,.1])
        print(f'{name} >{lo}um: c={s.x[2]:.2f}+-{J[2,2]**.5:.2f} p={s.x[1]:+.2f} rms chi {np.sqrt(2*s.cost/u.sum()):.2f}; c=0: p={s0.x[1]:+.2f} rms chi {np.sqrt(2*s0.cost/u.sum()):.2f}')
    print('   ratio/W80 raw ',np.round(y/R/np.median((y/R)[2:5]),3)); print('   ratio c=1     ',np.round((y-X)/(R-XR)/np.median(((y-X)/(R-XR))[2:5]),3))
def boxof(img): b,_=clipmean(img,m); d=img-b; return np.nansum(d[20:31],0),b
for t,tint in():
    s=star(t); run(t,s['std']/tint,s['sky']/tint)
for pre in sys.argv[1:]:
    fs=sorted(glob.glob(W+f'out/{pre}*npz'))
    if not fs: continue
    bx,b=boxof(np.nanmean([fr(f) for f in fs],0)); run(pre,bx,b,pre[:7])
