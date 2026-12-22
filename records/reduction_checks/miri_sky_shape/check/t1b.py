"""T1b: columns 6-11 px from the trace (outside our aperture, outside charge spreading; sky there is nearly the under-trace value)"""
import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
e=np.load(W+'work/eshape.npy'); S={t:star(t) for t in('WASP-39b','HAT-P-12b','WASP-107b','WASP-80b','HD209458b')}; wl=S['WASP-39b']['wl']
i=np.arange(49); near=(abs(i-25)>=6)&(abs(i-25)<=11)
for ref in('WASP-80b','HD209458b'):
  for t in('WASP-39b','HAT-P-12b','WASP-107b'):
    o=[]
    for a,b in BANDS:
        r=(wl>=a)&(wl<b); f=lambda q:(np.nanmean(S[q]['med'][:,r]/S[q]['opt'][r],1),np.nanmean(e[:,r]*S[q]['sky'][r]/S[q]['opt'][r],1))
        p,x=f(t); p0,x0=f(ref); y=(p-p0)[near]; X=(x-x0)[near]
        k=y.sum()/X.sum(); se=np.std(y-k*X,ddof=1)*np.sqrt(near.sum())/abs(X.sum()); o.append('%.2f(%.2f)'%(k,se))
    print(ref,t,*o)
