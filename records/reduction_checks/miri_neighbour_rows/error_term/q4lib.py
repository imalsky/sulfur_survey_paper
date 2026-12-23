from core import *
def add(o,z): 
    w0=setup(o,o.q0,[o.r1],tr=False)[0][0]; e0=o.sw*np.linalg.norm(w0)*1e6; a=np.linspace(0,400,801); L=np.array([-.5*np.sum(np.log(1+(x/e0)**2)[None]+z**2/(1+(x/e0)**2)[None]) for x in a]); P=np.exp(L-L.max());P/=P.sum(); c=np.cumsum(P); return a[L.argmax()],a[np.searchsorted(c,.16)],a[np.searchsorted(c,.84)],e0
