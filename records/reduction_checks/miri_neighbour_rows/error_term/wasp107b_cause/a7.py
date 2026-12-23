"""Whittle likelihood of the row by row slow noise: exchange between neighbour rows (each row boundary its own 1/f process) against noise independent in each row, plus a smooth common part"""
from rows import *
from scipy.optimize import minimize
def D_(F,X):
    """rows x boundaries: a boundary value x (fraction of the flux at the boundary) adds to one row and leaves the next"""
    n=len(F); x0=X[0]; D=np.zeros((n,X[-1]-x0+2))
    for r in range(n):
        lo=F[r] if r==0 or X[r]-X[r-1]>1 else .5*(F[r]+F[r-1]); hi=F[r] if r==n-1 or X[r+1]-X[r]>1 else .5*(F[r]+F[r+1]); D[r,X[r]-x0+1]+=hi/F[r]; D[r,X[r]-x0]-=lo/F[r]
    return D
def prep(v,fmax=40,skip=None):
    z=np.load('rows_'+v+'.npz'); o=load(v,1); h=o.h; Y=z['Y']; A=np.stack([o.q0,np.ones(o.n),h-h.mean()]+([np.exp(-r/24*h) for r in (20,60)] if o.ramp else []),1); q=np.linalg.qr(A)[0]; R=(Y-q@(q.T@Y))*1e6
    dt=np.median(np.diff(h)); F=np.fft.rfft(R,axis=0)*np.sqrt(2*dt/o.n); f=np.fft.rfftfreq(o.n,dt); hi=f>.5*f[-1]; G=F[hi]; w=(abs(G)**2).mean(0); g=G/np.sqrt(w); rho=[(g[:,j:]*g[:,:g.shape[1]-j].conj()).real.mean() for j in (1,2)]
    n=len(w); C=np.eye(n)+sum(r*(np.eye(n,k=j)+np.eye(n,k=-j)) for j,r in zip((1,2),rho)); W=C*np.sqrt(np.outer(w,w)); k0=4 if o.ramp else 3
    m=(np.arange(len(f))>=k0)&(f<=fmax); return f[m],F[m],W,D_(z['F'],z['X']),z['W'],z['X'],z['F'],o
def nll(f,F,W,parts):
    """parts: list of (spatial cov, psd(f))"""
    L=np.linalg.cholesky(W); Li=np.linalg.inv(L); y=F@Li.T; S=[Li@s@Li.T for s,_ in parts]; I=np.eye(len(W)); t=0
    if len(S)==1:
        e,U=np.linalg.eigh(S[0]); y=y@U; d=1+parts[0][1][:,None]*np.maximum(e,0)[None]; return (np.log(d)+abs(y)**2/d).sum()
    for i in range(len(f)):
        C=I+sum(p[i]*s for s,(_,p) in zip(S,parts)); c=np.linalg.cholesky(C); u=np.linalg.solve(c,y[i]); t+=2*np.log(np.diag(c)).sum()+(abs(u)**2).sum()
    return t
if __name__=='__main__':
    for v in VIS:
        f,F,W,D,w,X,fl,o=prep(v,30); n=len(W); E=D@D.T; J=np.exp(-np.abs(np.subtract.outer(w,w))/1.); P=lambda la,al:np.exp(2*la)*f**-al
        base=nll(f,F,W,[(E,P(-20,1.))]); out=[]
        fit=lambda fn,x0:minimize(fn,x0,method='Nelder-Mead',options=dict(xatol=.01,fatol=.05,maxiter=400))
        a=fit(lambda x:nll(f,F,W,[(E,P(*x))]),[5.1,1.2]); b=fit(lambda x:nll(f,F,W,[(np.eye(n),P(*x))]),[5.4,1.2])
        print('%-10s n f %d | lnL over white: exchange %.1f (A %.0f ppm h^.5 per boundary, slope %.2f) | independent rows %.1f (%.0f, %.2f)'%(v,len(f),base-a.fun,np.exp(a.x[0]),a.x[1],base-b.fun,np.exp(b.x[0]),b.x[1]),flush=True)
        c=fit(lambda x:nll(f,F,W,[(E,P(x[0],x[1])),(J,P(x[2],x[3]))]),[a.x[0],a.x[1],3.,.5]); print('     exchange + smooth common %.1f: A %.0f slope %.2f | common %.0f slope %.2f'%(base-c.fun,np.exp(c.x[0]),c.x[1],np.exp(c.x[2]),c.x[3]),flush=True)
        g=fit(lambda x:nll(f,F,W,[(E,P(x[0],x[1])),(J,P(x[2],x[3])),(np.eye(n),P(x[4],1.))]),list(c.x)+[3.5]); print('     + independent rows (slope 1) %.1f: exchange A %.0f slope %.2f | common %.0f %.2f | independent %.0f'%(base-g.fun,np.exp(g.x[0]),g.x[1],np.exp(g.x[2]),g.x[3],np.exp(g.x[4])),flush=True)
