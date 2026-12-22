"""Known transit in (star model + real blank-sky integrations), through each geometry and the light-curve fit. True depth 21100 ppm in every bin."""
import warnings; warnings.filterwarnings('ignore')
import sys; from lib import *
from size import line
import batman
from scipy.optimize import least_squares
med=np.load(R/'med.npy'); z0=np.load(R/'geo_Eur.npz'); cen=z0['cen']; own=np.arange(9,1779); t=T[own]
p=batman.TransitParams(); p.t0,p.per,p.a,p.inc,p.ecc,p.w,p.limb_dark,p.rp,p.u=59791.1120684+49*4.0552842,4.0552842,11.39,87.7369,0,90,'quadratic',.0211**.5,[.077,.089]; m=batman.TransitModel(p,t); TR=m.light_curve(p); rng=np.random.default_rng(3)
s0=med-np.nanmean(med[:,np.r_[11:25,49:60]],1)[:,None]; y=np.arange(254); star=np.array([np.interp(y,y[np.isfinite(s0[:,c])],s0[np.isfinite(s0[:,c]),c]) if np.isfinite(s0[:,c]).any() else 0*y for c in range(72)]).T
star[:,(COL<28)|(COL>44)]=0; star=np.clip(star,0,None); lev=np.nanmean(med[:,np.r_[11:25,49:60]],1)      # the star is confined to 28-44: no wing in the side columns
def depth(y_):
    y_=y_/np.median(y_[TR==1]); 
    def f(v): p.rp=v[0]; return (y_-m.light_curve(p)*(v[1]+v[2]*(t-t.mean())))*1e3
    return 1e6*least_squares(f,[.145,1,0],x_scale=[.01,1e-3,1e-2]).x[0]**2
def cube(tag):
    with np.load(glob.glob(OUT+tag+'*.npz')[0]) as z: c=z['cube'][:,140:394].astype(float)/z['flat'][140:394]
    mean=blank(tag)[0]; q=fill(mean); c=np.where(np.isfinite(c)&(abs(c-mean)<6*np.nanstd(c,0)),c,q); return c*(lev/np.nanmean(q[:,np.r_[11:25,49:60]],1))[None,:,None]
print('recovered - injected depth, ppm, 1 um bands 5-10 (mean of the four bins)')
for G in geos():
    G.setup(med if G.flat else med*FLAT,cen); G.ok=np.ones_like(G.ok); ex={g_:G.excess(blank(g_,G.flat)[0]) for g_ in CODE+['jw02783002001']}
    for tag in ('flat sky','jw07487011001','jw07487008001','jw02961002001','jw02783002001'):
        sky=np.repeat(lev[:,None],72,1)[None] if tag=='flat sky' else cube(tag); pick=np.arange(len(t))%len(sky); F=np.empty((len(t),254)); B=F.copy()
        for a in range(0,len(t),200):
            i=slice(a,a+200); x=star[None]*TR[i,None,None]+sky[pick[i]]; F[i],B[i]=G.extract(x if G.flat else x*np.nan_to_num(FLAT,nan=1.))
        oth=[g_ for g_ in CODE if g_!=tag]; iv=np.array([1/blank(g_)[1] for g_ in oth]); M=np.c_[np.ones(len(oth)),iv-(1/blank(tag)[1] if tag!='flat sky' else .01)]; e=(np.linalg.pinv(M)@np.array([ex[g_] for g_ in oth]))[0]
        o=[[],[]]
        for b in range(5):
            v=[[depth(F[:,c].mean(1)),depth((F-e*B)[:,c].mean(1))] for c in (rows(5+b+.25*j,5+b+.25*j+.25) for j in range(4))]; [o[k].append(np.mean([q[k] for q in v])-21100) for k in (0,1)]
        print('%-8s %-14s plain'%(G.name,tag),' '.join('%+5.0f'%q for q in o[0]),'| with the correction from the other blanks',' '.join('%+5.0f'%q for q in o[1]),flush=True)
