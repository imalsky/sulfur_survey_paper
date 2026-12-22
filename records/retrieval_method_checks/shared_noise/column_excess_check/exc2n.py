import numpy as np
from exc import hp
def noise(z,v,win):
    r=z['res'].astype(float); W=z['W']; r=np.clip(r,-5*r.std(0),5*r.std(0)); h=hp(r.T,win)
    I=np.zeros(301);I[150]=1; g=(hp(I,win)**2).sum(); npar=4 if 'HD189' in v else 3
    var=h.var(1)*len(r)/(len(r)-npar)/g; return np.sqrt((W**2).sum(0)*var)*1e6,g
