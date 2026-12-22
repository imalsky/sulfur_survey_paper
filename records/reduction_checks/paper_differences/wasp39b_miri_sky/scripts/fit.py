"""Fit published and own light curves of one reduction, plain and with the sky correction of each blank. usage: fit.py Eur|SPA|Tib"""
import warnings; warnings.filterwarnings('ignore')
from lib import *
import batman, sys
from scipy.optimize import least_squares
k=sys.argv[1]
P0,PER,A_,INC=59791.1120684+49*4.0552842,4.0552842,11.39,87.7369
q12=np.loadtxt(glob.glob(str(W/'rec/Eureka*ECF*/WASP39b_Kipping*'))[0]); assert len(q12)==28
FIRST={'Eur':9,'SPA':112,'Tib':300}[k]; NC=26 if k=='Tib' else 28
z=np.load(R/f'lc_{k}.npz'); rz=np.load(R/'rec_lc.npz'); tr,yr,er=(rz[f'{k}_{a}'] for a in 'tfe'); ir=np.abs(T[None]-tr[:,None]).argmin(1); TAGS=list(z['tags'])
p=batman.TransitParams(); p.t0,p.per,p.a,p.inc,p.ecc,p.w,p.limb_dark=P0,PER,A_,INC,0,90,'quadratic'
def tm(t):
    p.rp=.145; p.u=[.1,.1]; return batman.TransitModel(p,t)
def transit(m,rp,q1,q2): p.rp=rp; s=np.sqrt(max(q1,0)); p.u=[2*s*q2,s*(1-2*q2)]; return m.light_curve(p)
def model(v,m,x,q):
    if k=='Eur': rp,q1,q2,c0,c1,r0,r1=v; return transit(m,rp,q1,q2)*(c0+c1*(x-x.mean()))*(1+r0*np.exp(-r1*x))
    if k=='SPA': rp,c0,c1,r0,r1=v; return transit(m,rp,*q)*c0*(1+r0*np.exp(-r1*x)+c1*(x-x.mean()))
    rp,q1,q2,c0,c1=v; return transit(m,rp,q1,q2)*(c0+c1*(x-x.mean()))
def fit(t,y,q,start=None,sg=None):
    g=np.isfinite(y); t,y=t[g],y[g]; n=np.median(y[t>P0+.07]); y=y/n; m=tm(t); x=t-T[9]
    if sg is None: sg=np.std(np.diff(y))/2**.5
    pri=(lambda v:[(v[1]-q[0])/.1,(v[2]-q[1])/.1]) if k!='SPA' else (lambda v:[])
    rat=(k!='Tib'); lo=[.05]+([0,0] if k!='SPA' else [])+[.9,-1]+([-.1,5. if k=='Eur' else 10.] if rat else []); hi=[.25]+([1,1] if k!='SPA' else [])+[1.1,1]+([.1,100. if k=='Eur' else 1000.] if rat else [])
    f=lambda v:np.r_[(y-model(v,m,x,q))/sg,pri(v)]; best=None
    st=[start] if start is not None else [np.array([.145]+(list(q) if k!='SPA' else [])+[1,0]+([.001,r] if rat else [])) for r in ((12,30,70) if rat else (0,))]
    for v0 in st:
        s=least_squares(f,np.clip(v0,np.array(lo)+1e-9,np.array(hi)-1e-9),bounds=(lo,hi),x_scale=np.array([.01]+([.1,.1] if k!='SPA' else [])+[1e-3,1e-2]+([1e-3,20] if rat else [])),xtol=1e-10,ftol=1e-10)
        if best is None or s.cost<best.cost-1e-6: best=s
    J=best.jac; c=np.linalg.pinv(J.T@J); return best.x,1e6*best.x[0]**2,1e6*2*best.x[0]*c[0,0]**.5,sg,best.x[-1] if rat else 0
def cm(lc,t):
    """Tiberius common mode: quadratic trend of the white curve with a free transit."""
    w=np.nanmean(lc[:25],0); w=w/np.median(w[t>P0+.07]); m=tm(t); x=t-t.mean(); s=least_squares(lambda v:(w-transit(m,v[0],v[1],v[2])*(v[3]+v[4]*x+v[5]*x*x))*2000,[.145,.03,.24,1,0,0],bounds=([.1,0,0,.9,-1,-9],[.2,1,1,1.1,1,9])); v=s.x; return v[3]+v[4]*x+v[5]*x*x
own=np.arange(FIRST,len(T)); t=T[own]; F=z['lc'][:NC][:,own]; K=z['leak'][:,:NC][:,:,own]; B=z['bg'][:NC][:,own]
med9=np.median(K[[TAGS.index(a) for a in LONG]],0); fr=med9.mean(1)/F.mean(1)
C0=cm(F,t) if k=='Tib' else 1.; res=[]
for c in range(NC):
    q=q12[c]; o=F[c]/C0; v,d0,e0,sg,r=fit(t,o,q); row=dict(c=c,own=d0,eown=e0,r=r)
    row['blank']=[fit(t,(F[c]-K[j,c])/C0,q,v)[1]-d0 for j in range(len(TAGS))]; row['med']=fit(t,(F[c]-med9[c])/C0,q,v)[1]-d0
    y=yr[c].copy(); y[(y<.5*np.nanmedian(y))]=np.nan; vr,dr,errr,s2,rr=fit(tr,y,q); b=np.nanmedian(y[tr>P0+.07]); s_=np.array([(K[j,c].mean()/F[c][t>P0+.07].mean()) for j in range(len(TAGS))])
    lk=med9[c]/np.median(F[c][t>P0+.07]); lk=lk[np.searchsorted(own,np.clip(ir,FIRST,None))]; row.update(rec=dr,erec=errr,rrec=rr,recmed=fit(tr,y-b*lk,q,vr)[1]-dr,recblank=[fit(tr,y-b*x_,q,vr)[1]-dr for x_ in s_])
    # same photons: published minus own plain curve, amplitude on a transit shape
    i=ir; u=np.isfinite(y)&(i>=FIRST); a=(y/b)[u]; oo=F[c][np.clip(i-FIRST,0,None)][u]/np.median(F[c][t>P0+.07]); D=a-oo; D=np.where(abs(D-np.median(D))>5*1.4826*np.median(abs(D-np.median(D))),np.nan,D); x=tr[u]-tr[u].mean(); S=(1-transit(tm(tr[u]),.145,*q)); S=S/S.max(); g=np.isfinite(D)
    M=np.c_[S,np.ones(len(x)),x]+0; M=np.c_[M,x*x] if k=='Tib' else np.c_[M,np.exp(-(tr[u]-T[9])*30)]; H=np.linalg.pinv(M[g]); co=H@D[g]; rs=D[g]-M[g]@co; L=60; m_=len(rs)//L; rb=rs[:m_*L].reshape(m_,L); eb=np.sqrt(((H[0][:m_*L].reshape(m_,L)*rb).sum(1)**2).sum()); row.update(same=-1e6*co[0],esame=1e6*eb)
    row['same']=1e6*(-co[0]); res.append(row); print(k,'%.3f'%(EDGES[c]+.125),'own %6.0f +- %3.0f | published curve refit %6.0f +- %3.0f | correction own %+4.0f, on theirs %+4.0f | their depth - ours, same photons %+5.0f +- %3.0f | expected if removed %+4.0f'%(d0,e0,dr,errr,row['med'],row['recmed'],row['same'],row['esame'],row['med']),flush=True)
np.savez(R/f'fit_{k}.npz',tags=TAGS,fr=fr,**{a:np.array([r_[a] for r_ in res]) for a in res[0]})
