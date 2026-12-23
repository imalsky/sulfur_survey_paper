"""a) flux per pixel of trace motion by time scale; b) spectrum of the white flux before/after each removal; c) by detector row, box vs optimal, sky, width (HD209458b)"""
from lib import *
import celerite2; from celerite2 import terms as T_
class terms:
    """times in seconds: the Matern term's small frequency eps must stay far below 1/span"""
    Matern32Term=staticmethod(lambda sigma,rho:T_.Matern32Term(sigma=sigma,rho=rho,eps=1e-6))
from scipy.optimize import minimize
from fold import harm
def smooth(t,y):
    """GP prediction of a series from itself (Matern-3/2, maximum likelihood): its smooth part"""
    s=sptp(y); y=y-y.mean(); best=None
    for l0 in (30,300,3000):
        def nll(p):
            if not(-8<p[0]<3 and np.log(5)<p[1]<np.log(3e4) and abs(p[2])<1): return 1e12
            return -celerite2.GaussianProcess(terms.Matern32Term(sigma=np.exp(p[0]),rho=np.exp(p[1])),t=t,yerr=np.exp(p[2])).log_likelihood(y/s)
        r=minimize(nll,[-1,np.log(l0),0],method='Nelder-Mead'); best=r if best is None or r.fun<best.fun else best
    p=best.x; g=celerite2.GaussianProcess(terms.Matern32Term(sigma=np.exp(p[0]),rho=np.exp(p[1])),t=t,yerr=np.exp(p[2]))
    nl0=celerite2.GaussianProcess(terms.Matern32Term(sigma=1e-6,rho=100.),t=t,yerr=np.std(y/s)).log_likelihood(y/s)
    g.log_likelihood(y/s); return g.predict(y/s,t=t)*s,np.exp(p[0])*s,np.exp(p[1]),-best.fun-nl0
if __name__=='__main__':
    BB=[(3600,1e5),(1200,3600),(600,1200),(370,410),(300,370),(185,205),(125,135),(60,120),(20,60)]
    from astropy.timeseries import LombScargle
    for v in VIS:
        b=bins(v); a=s3a(v); A=base(v,b); t=(b['t']-b['t'][0])*86400; Y=b['Y']*1e6; w=1/sptp(Y)**2; w=w/w.sum(); F={'white':Y@w,'blue':Y[:,:10]@(w[:10]/w[:10].sum()),'red':Y[:,10:]@(w[10:]/w[10:].sum())}
        cy=clean(a['cy'])*1e3; sy=clean(a['sy'])*1e3; dt=np.median(np.diff(t)); print('=====',v)
        s,am,rh,dl=smooth(t,resid(A,cy[:,None])[:,0]); s2,am2,rh2,dl2=smooth(t,resid(A,sy[:,None])[:,0]); print('  position GP: amp %.2f mpx rho %.0f s dlnL %.0f, rms of smooth part %.2f | width: amp %.2f rho %.0f dlnL %.0f'%(am,rh,dl,s.std(),am2,rh2,dl2))
        def cf(x,y,B=A):
            q=np.linalg.pinv(np.c_[x-x.mean(),B])[0]; return q@y,sptp(y)*np.sqrt(q@q)
        for k,y in F.items():
            hp=cf(np.diff(cy),np.diff(y),np.ones((len(y)-1,1))); print('  %-5s flux ppm per mpx: point-to-point %.1f+-%.1f'%(k,*hp),'| raw %.1f+-%.1f'%cf(cy,y),'| '.join(' boxcar %d s %.1f+-%.1f'%((x,)+cf(np.convolve(np.r_[[cy[0]]*(m//2),cy,[cy[-1]]*(m//2)],np.ones(m)/m,'valid'),y)) for x in (15,30,60,120,240) if (m:=int(x/dt)//2*2+1)>1),'| GP smooth %.1f+-%.1f'%cf(s,y),'| width smooth %.1f+-%.1f'%cf(s2,y))
        H=harm(t,389.7 if v!='WASP-80b' else 401.6,3); f=np.arange(1/t[-1],1/20,1/t[-1]/2)
        print('  periods        '+' '.join('%9s'%('%g-%g'%x) for x in BB))
        for nm,X in (('none',A),('position raw',np.c_[A,cy]),('position smooth',np.c_[A,s]),('periodic',np.c_[A,H]),('smooth+width',np.c_[A,s,s2]),('per+smooth',np.c_[A,s,H])):
            for k in ('white','blue'):
                y=resid(X,F[k][:,None])[:,0]; p=LombScargle(t,y).power(f,normalization='psd')/sptp(y)**2; print('  %-16s%-6s'%(nm,k)+' '.join('%9.2f'%p[(1/f>=x[0])&(1/f<x[1])].mean() for x in BB))
