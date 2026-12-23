from lib import *
import sys
for v in VIS:
    o=load(v)
    for nm,K,pr in (('white',WH,None),('GP',mat(),pubprior)):
        d,e=run(o,o.Y,K,prior=pr); z=zs(d[1:],e[1:]); s=sc(d[1:],e[1:])
        print('==',v,nm,'median %.2f'%np.median(s),'per pos',s,'k',o.k); print('  rms z per bin',np.sqrt((z**2).mean(0))); print('  real err',e[0].round(0),'med fake err %.0f'%np.median(e[1:]))
        if nm=='GP' or v=='WASP-107b': print(np.round(z,1)); print('  mean dip per pos',np.average(d[1:],axis=1,weights=1/e[1:]**2).round(0),'+-',np.sqrt(1/(1/e[1:]**2).sum(1)).round(0))
