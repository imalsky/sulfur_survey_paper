from rows import *
from scipy.optimize import minimize
def psd(o,Y):
    h=o.h; A=np.stack([o.q0,np.ones(o.n),h-h.mean()]+([np.exp(-r/24*h) for r in (20,60)] if o.ramp else []),1); q=np.linalg.qr(A)[0]; R=Y-q@(q.T@Y)
    F=np.fft.rfft(R,axis=0)[1:]; dt=np.median(np.diff(h)); return np.arange(1,len(F)+1)/(o.n*dt),2*dt*abs(F)**2/o.n    # per hour, one-sided (units^2 h)
def fit(f,p,f0=1.,skip=3):
    """Whittle: white w and A f^-a, one w per column, shared relative amplitude A (ppm^2 h at 1/h) and slope"""
    f=f[skip:];p=p[skip:]*1e12; w0=p[f>.5*f[-1]].mean(0)
    def nl(x): S=x[2]*w0[None]+np.exp(x[0])*f[:,None]**-x[1]; return (np.log(S)+p/S).sum() if x[2]>0 else 1e99
    b=min((minimize(nl,[np.log(w0.mean()*.1*a),s,1.],method='Nelder-Mead',options=dict(maxiter=2000,xatol=1e-4,fatol=1e-3)) for a in (.1,1) for s in (.6,1.2)),key=lambda r:r.fun)
    n0=(np.log(w0)+p/w0).sum(); x=b.x; H=np.zeros((2,2)); h=[.05,.05]
    f2=lambda a,c:nl([x[0]+a,x[1]+c,x[2]]); H[0,0]=(f2(.05,0)-2*b.fun+f2(-.05,0))/.0025; H[1,1]=(f2(0,.05)-2*b.fun+f2(0,-.05))/.0025; H[0,1]=H[1,0]=(f2(.05,.05)-f2(.05,-.05)-f2(-.05,.05)+f2(-.05,-.05))/.01
    s=np.sqrt(np.diag(np.linalg.inv(H))); return x,s,n0-b.fun,w0
if __name__=='__main__':
    ed=np.array([.12,.35,.7,1.4,3,6,12,25,50,100,300])
    for v in VIS:
        z=np.load('rows_'+v+'.npz'); o=load(v,1); Y=z['Y']
        for nm,A in (('bins <7.5',o.Y[:,:10]),('bins >7.5',o.Y[:,10:]),('rows <7.5',Y[:,z['W']<7.5]),('rows >7.5',Y[:,z['W']>=7.5])):
            f,p=psd(o,A); x,s,g,w0=fit(f,p); m=lambda q:np.exp(x[0]/2)*np.sqrt(1)
            print('%-10s %s 1/f amp %.0f +- %.0f ppm h^.5 at 1/h, slope %.2f +- %.2f, w scale %.3f, dlnL %.1f | knee 1/h %.1f'%(v,nm,np.exp(x[0]/2),np.exp(x[0]/2)*s[0]/2,x[1],s[1],x[2],g,(np.exp(x[0])/w0.mean())**(1/x[1])),
              '| P/white by f',' '.join('%.1f'%np.mean((p[(f>a)&(f<=b)]*1e12/w0)) for a,b in zip(ed[:-1],ed[1:]) if ((f>a)&(f<=b)).any()))
