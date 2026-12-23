from lib import *
import lib
def flicker(A,al=1.,span=11.,T0=10/3600,ratio=4.):
    """1/f^al noise as a sum of exponential kernels: one-sided PSD A^2 f^-al (units^2 h, f per h) between 1/(2 pi 10 span) and 1/(2 pi 10 s)"""
    rk=T0*ratio**np.arange(int(np.ceil(np.log(10*span/T0)/np.log(ratio)))+1); D=np.log(ratio)
    # sum_k c rho^(al-1) 4 rho/(1+(2 pi f rho)^2) -> c/D * 4 (2 pi f)^-al * pi/(2 sin(pi al/2)) = A^2 f^-al
    c=A*A*D*(2*np.pi)**al*2*np.sin(np.pi*al/2)/(4*np.pi); w=c*rk**(al-1)
    k=terms.RealTerm(a=w[0],c=1/rk[0])
    for a,r in zip(w[1:],rk[1:]): k=k+terms.RealTerm(a=a,c=1/r)
    return k
class Flk(tuple): pass
_k=lib.kern
def kern(p): return flicker(p[0],p[1]) if isinstance(p,Flk) else _k(p)
lib.kern=kern
AF=np.geomspace(.001,3,24)   # amplitude over white sample sigma, h^.5 at 1/h
def fgrid(als=(1.,),amps=AF,lp=None): return [(Flk((a,al)),0.) for al in als for a in amps]
def fprior(p,sg,lo=3e-6,hi=3e-3):
    """log-uniform amplitude 3 to 3000 ppm h^.5"""
    x=p[0]*sg; return np.where((x<lo)|(x>hi),-np.inf,0.)
def sim1f(n,dt,A,al,m,rng,over=8):
    """n x m draws of 1/f^al with one-sided PSD A^2 f^-al"""
    N=int(n*over); N+=N%2; f=np.fft.rfftfreq(N,dt); S=np.zeros_like(f); S[1:]=A*A*f[1:]**-al; z=(rng.standard_normal((len(f),m))+1j*rng.standard_normal((len(f),m)))*np.sqrt(S*N/dt/4)[:,None]
    return np.fft.irfft(z,N,axis=0)[:n]
