"""Grid-marginalised Matern-3/2 GP per bin, all candidate regressors in one Gram matrix. Prior: ln variance U(-22,-8), ln length/day U(-8,0)."""
from lib import *
import celerite2
from fold import harm, scan
from diag import smooth, terms
KF=(-1.3,-1,-.7,-.4,.4,.7,1,1.3); RHO=np.exp(np.linspace(-8,0,14))*86400; AMP=np.exp(np.linspace(-6,3.2,24))
RT=np.linspace(5,100,20)
def tbin(t,arrs,L):
    """mean in time bins of L seconds (None: native); bins under half full are dropped"""
    if L is None: return t,arrs,np.ones(len(t))
    s=((t-t[0])/L).astype(int); u,s,c=np.unique(s,return_inverse=True,return_counts=True); k=c>=.5*np.median(c)
    B=lambda a:np.stack([np.bincount(s,a[:,j])/c for j in range(a.shape[1])],1)[k]
    return (np.bincount(s,t)/c)[k],[B(a) for a in arrs],c[k]
class Visit:
    def __init__(o,v,L=None,Y=None):
        b=bins(v); a=s3a(v); t=(b['t']-b['t'][0])*86400; A=base(v,b); o.v=v; o.b=b; o.ramp=bool(b['ramp']); o.tn=t
        cy=clean(a['cy'])*1e3; sy=clean(a['sy'])*1e3; rc=resid(A,cy[:,None])[:,0]
        o.P=(P:=np.exp(np.arange(np.log(330),np.log(460),.002)))[scan(A,cy,t,P,3).argmax()]; o.s=smooth(t,rc)
        C=np.c_[b['q0'],np.ones(len(t)),(t-t.mean())/t[-1],((t-t.mean())/t[-1])**2,cy-cy.mean(),o.s[0]-o.s[0].mean(),smooth(t,resid(A,sy[:,None])[:,0])[0],harm(t,o.P,3)]
        o.name={'q0':[0],'1':[1],'x':[2],'x2':[3],'raw':[4],'smooth':[5],'width':[6],'per':list(range(7,13))}
        E=np.exp(-np.outer(t/86400,RT)) if o.ramp else np.zeros((len(t),0)); o.fin=b['fin']; o.Yn=b['Y']; o.X0=np.c_[C,b['Q'],E]; o.C0=C; o.nq=13; o.nr=13+b['Q'].shape[1]
        o.pos=[int(np.argmin(abs(o.fin-k))) for k in KF if np.min(abs(o.fin-k))<.01]; o.rebin(L)
    def rebin(o,L):
        if L is None and o.v=='HD209458b': L=4*1.27243
        o.L=L; o.t,(o.X,),o.c=tbin(o.tn,[o.X0],L); o.setY(o.Yn)
        o.sc=np.sqrt((o.X**2).mean(0)); o.X=o.X/o.sc
        o.gp=[celerite2.GaussianProcess(terms.Matern32Term(sigma=a,rho=r),t=o.t,yerr=np.sqrt(np.median(o.c)/o.c)) for r in RHO for a in AMP]+[celerite2.GaussianProcess(terms.Matern32Term(sigma=1e-7,rho=100.),t=o.t,yerr=np.sqrt(np.median(o.c)/o.c))]
        o.KX=[g.apply_inverse(o.X) for g in o.gp]; o.G=[o.X.T@k for k in o.KX]; o.ld=[np.log(g._d).sum() for g in o.gp]
    def setY(o,Yn):
        s=sptp(Yn[:,:]) ; Y=tbin(o.tn,[Yn],o.L)[1][0]; o.sg=s/np.sqrt(np.median(o.c)); o.Y=(Y-Y.mean(0))/o.sg
    def rhs(o,Y=None):
        Y=o.Y if Y is None else Y; o.R=[(k.T@Y,(Y*g.apply_inverse(Y)).sum(0)) for g,k in zip(o.gp,o.KX)]; o.nY=Y.shape[1]
    def fit(o,j=None,reg=(),poly=1,white=False,sg=None,rhomin=0,full=False):
        """j None: real transit; else index into fin. Returns depth and error in ppm (and the posterior over kernels)"""
        sg=np.tile(o.sg,o.nY//len(o.sg)) if sg is None else sg; tg=0 if j is None else o.nq+j
        c0=[tg]+([0] if j is not None else [])+[1,2]+([3] if poly==2 else [])+sum((o.name[r] for r in reg),[])
        ks=[len(o.gp)-1] if white else range(len(o.gp)-1); a,s2,L=[],[],[]
        for k in ks:
            G=o.G[k]; b,yy=o.R[k]
            for q in range(len(RT) if o.ramp else 1):
                c=c0+([o.nr+q] if o.ramp else []); M=np.linalg.cholesky(G[np.ix_(c,c)]); Mi=np.linalg.inv(M); u=Mi@b[c]; rss=yy-(u*u).sum(0); nu=len(o.t)-len(c)
                a.append(Mi[:,0]@u); s2.append((Mi[:,0]**2).sum()*rss/nu); L.append(-nu/2*np.log(rss)-o.ld[k]/2-np.log(np.diag(M)).sum())
        a,s2,L=(np.array(z).reshape(len(ks),-1,o.nY) for z in (a,s2,L))
        if not white:
            lv=2*(np.log(np.tile(AMP,len(RHO)))[:,None]+np.log(sg)); L=L+np.where((lv<-22)|(lv>-8),-np.inf,0)[:,None]; L=L+np.where(np.repeat(RHO,len(AMP))<rhomin,-np.inf,0)[:,None,None]
        p=np.exp(L-L.max((0,1))); p/=p.sum((0,1)); m=(p*a).sum((0,1)); e=np.sqrt((p*(s2+(a-m)**2)).sum((0,1))); f=sg/o.sc[tg]*1e6
        if full:
            q=p.sum(1).reshape(len(RHO),len(AMP),-1); return m*f,e*f,q
        return m*f,e*f
def ratio(d,e):
    """scatter of 20 bins about their weighted mean over the quoted error"""
    w=1/e**2; m=(w*d).sum(-1,keepdims=True)/w.sum(-1,keepdims=True); return np.sqrt((w*(d-m)**2).sum(-1)/19)
