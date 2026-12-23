"""Data only: GP score over all row shifts and widths of the bins, and one edge at a time"""
from a7 import *
import sys
v=sys.argv[1]; z=np.load('rows_'+v+'.npz'); o=load(v); X=z['X'];w=z['W'];fl=z['F'];Y=z['Y'];nb=o.nb
if nb>1: m=len(Y)//nb*nb; Y=Y[:m].reshape(m//nb,nb,-1).mean(1)
G=mat(np.geomspace(29/3600,24,11),np.geomspace(.001,25,17)); n=len(w)
def score(Ms):
    N=[len(M) for M in Ms]; A=np.concatenate(Ms); d,e=run(o,Y@A.T,G,prior=pubprior); c=np.cumsum([0]+N); return [np.median(sc(d[1:,a:b],e[1:,a:b])) for a,b in zip(c[:-1],c[1:])]
def mk(br): # breakpoints: detector-row half-integers, descending wavelength order
    M=np.stack([np.where((X<a)&(X>b),fl,0.) for a,b in zip(br[:-1],br[1:])]); M=M[M.sum(1)>0]; return M/M.sum(1,keepdims=True)
b0=((w-5)/.25).astype(int); br=[X[b0==0].max()+.5]+[X[b0==i].min()-.5 for i in range(20)]; br=np.array(br)
P0=mk(br); s0=score([P0])[0]; print(v,'production',round(s0,2))
sh=range(-6,7); print(' shift of all edges, rows',list(sh)); r=score([mk(np.clip(br+s,X.min()-.5,X.max()+.5)) for s in sh]); print('   ',np.round(r,2))
W_=[];T_=[]
for wd in (.15,.2,.25,.3,.35,.4,.5):
    for ph in np.linspace(0,1,8,endpoint=False):
        e=np.arange(5+ph*wd,10.001,wd); M=np.stack([np.where((w>=a)&(w<b),fl,0.) for a,b in zip(e[:-1],e[1:])]); M=M[(M>0).sum(1)>0]; W_.append(M/M.sum(1,keepdims=True)); T_.append(wd)
r=np.array(score(W_)); T_=np.array(T_)
for wd in np.unique(T_): q=r[T_==wd]; print('   width %.2f um, 8 phases: %s mean %.2f sd %.2f'%(wd,q.round(2),q.mean(),q.std()))
if v=='WASP-107b':
    Ms=[];tg=[]
    for i in range(21):
        for s in (-1,1): b=br.copy(); b[i]+=s; Ms.append(mk(b)); tg.append((i,s))
    r=score(Ms); print(' one edge moved by one row: score change'); [print('    edge at row %.1f (%.2f um) -1: %+.2f +1: %+.2f'%(br[i],5+.25*i,r[2*i]-s0,r[2*i+1]-s0)) for i in range(21)]
    Ms=[]; 
    for k in range(n): f2=fl.copy(); f2[k]=0; M=np.where(P0>0,f2,0); Ms.append(M/M.sum(1,keepdims=True))
    r=np.array(score(Ms)); i=np.argsort(r)[:8]; print(' leave one row out: lowest',[(int(X[k]),round(r[k],2)) for k in i],'highest',[(int(X[k]),round(r[k],2)) for k in np.argsort(-r)[:5]],'sd %.2f'%r.std())
