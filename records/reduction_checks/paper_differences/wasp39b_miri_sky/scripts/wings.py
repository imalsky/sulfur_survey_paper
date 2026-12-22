"""Depth against distance from the trace, beside what the blanks' leftover predicts; and where the pixel chi-square of ktest comes from."""
import warnings; warnings.filterwarnings('ignore')
from lib import *
import batman
from size import line
X=np.load(R/'clean.npy').astype('f4'); keep=np.arange(9,len(T)); t=T[keep]; p=batman.TransitParams(); p.t0,p.per,p.a,p.inc,p.ecc,p.w,p.limb_dark,p.rp,p.u=59791.1120684+49*4.0552842,4.0552842,11.39,87.7369,0,90,'quadratic',.1455,[.077,.089]
D=1-batman.TransitModel(p,t).light_curve(p); D/=.1455**2; A=np.c_[D,np.ones(len(t)),t-t.mean(),np.exp(-30*(t-t[0]))]; H=np.linalg.pinv(A); L=75; n=len(t); static=np.isnan(X).all(0)
def fit(y): c=H@y; r=y-A@c; m=n//L; e=np.sqrt(((H[0][:m*L].reshape(m,L)*r[:m*L].reshape(m,L)).sum(1)**2).sum()); return -c[0],c[1],e
tot={}
for G in geos()[:3]:
    Y=X[keep]*(1 if G.flat else FLAT.astype('f4')); Y-=np.stack([G.background(y.astype(float)) for y in Y]).astype('f4'); f=lambda tag:(lambda s:(s-G.background(s))/np.nanmean(G.background(s)[:,31:41],1)[:,None])(fill(blank(tag,G.flat)[0])); e=line(np.array([f(q) for q in CODE]))[0]; lev=np.load(R/f'geo_{G.name[:3]}.npz')['B']; E=e*lev[:,None]
    print('\n==',G.name)
    for lo,hi in ((5,6),(6,8),(8,10)):
        r=rows(lo,hi); core=None; print('  %d-%d um  |dx|: depth, predicted from the blanks (ppm)'%(lo,hi)); line_=''; chi=[0,0]; acc=[]
        g=lambda cols:[(a,b) for a in r for b in cols if not static[a,b]]
        def S(cols): q=np.array(g(cols)); return Y[:,q[:,0],q[:,1]].astype(float).sum(1),E[q[:,0],q[:,1]].sum()
        y,k=S(range(34,39)); a,b,s=fit(y); a0,b0=a,b; d=1e6*a/(b-k)   # corrected core depth
        for j in range(0,10):
            y,k=S([36] if j==0 else [36-j,36+j]); a,b,s=fit(y); dj,ej=1e6*a/b,1e6*s/b; pr=d*(1-k/b); line_+='   %d: %6.0f +- %4.0f (%6.0f)'%(j,dj,ej,pr)+('\n' if j%4==3 else '')
            if j>=3: chi[0]+=((dj-pr)/ej)**2; chi[1]+=((dj-d)/ej)**2; acc.append((dj,ej,k/b))
        print(line_,'\n    core depth %.0f; |dx| 3-9: chi2 with the leftover %.1f, with none %.1f (7 points)'%(d,*chi)); q=np.array(acc); f0=1e6*a0/b0; w=1/q[:,1]**2; kk=((1-q[:,0]/d)*q[:,2]*w).sum()/(q[:,2]**2*w).sum(); c2=lambda z:(((q[:,0]-z)/q[:,1])**2).sum(); ch=c2(d*(1-kk*q[:,2])); print('    against the plain core depth %.0f: chi2 %.1f; best size k (core fixed, leftover taken at k=1 there) %.2f +- %.2f, chi2 %.1f, error scaled by it'%(f0,c2(f0),kk,(1/d/(q[:,2]**2*w).sum()**.5)*max(1,(ch/6)**.5),ch))
