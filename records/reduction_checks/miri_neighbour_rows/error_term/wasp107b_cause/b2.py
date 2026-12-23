"""Fake-dip scores expected for the measured detector noise, against the observed ones"""
from sim import *
import sys
for v in sys.argv[1].split(','):
    p=prep(v,30); o=load(v); M=group(p[4],p[6]); NS=int(sys.argv[2]); rng=np.random.default_rng(5)
    SET={'white only':(0,0),'white+common':(0,1),'white+exchange+common':(1,1)}; ys=[np.concatenate([e@M.T for e in simrows(v,NS,rng,ex=a,co=b,prepd=p)],1) for a,b in SET.values()]; Y=np.concatenate([o.Y]+ys,1)
    for nm,K,pr in (('white',WH,None),('mat',mat(),pubprior),('1/f',fgrid(),fprior)):
        d,e=run(o,Y,K,prior=pr); S=lambda a,b:np.median(np.stack([sc(d[1:,i:i+20],e[1:,i:i+20]) for i in range(a,b,20)],0),1); obs=S(0,20)[0]
        for q,s in enumerate(SET):
            a=20+20*NS*q; m=S(a,a+20*NS); r=d[0,a:a+20*NS]/e[0,a:a+20*NS]; print('%-10s fit %-6s data %.2f | sim %-22s %.2f +- %.2f, P(sim>=data) %.2f | real-transit pull rms %.2f'%(v,nm,obs,s,m.mean(),m.std(),(m>=obs).mean(),np.sqrt((r**2).mean())),flush=True)
