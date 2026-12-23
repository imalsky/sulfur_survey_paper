"""Bin noise fixed from the rows of the same visit: white + boundary exchange (1/f^al) + common part; no free amplitude per bin"""
from sim import *
from celerite2 import GaussianProcess
def rowpar(v,p):
    f,F,W,D,w,X,fl,o=p; M=group(w,fl); return M,np.sqrt(((M@D)**2).sum(1))
def fitfix(o,Y,amp,al,B,be,pos=None,scale=(1.,)):
    """amp: exchange amplitude of each bin (ppm h^.5); grid scale multiplies it with equal prior; common B,be. Each bin its own kernel"""
    out=[]
    nb=len(amp); D_=[];E_=[]
    for b in range(nb):
        c=np.arange(b,Y.shape[1],nb); sg=np.median(np.std(np.diff(Y[:,c],axis=0),axis=0))/2**.5; KS=[(Two((s*amp[b]*1e-6/sg,al,B*1e-6/sg,be)),0.) for s in scale]; d,e=run(o,Y[:,c],KS,pos=pos); D_.append(d);E_.append(e)
    d=np.empty((D_[0].shape[0],Y.shape[1])); e=d.copy()
    for b in range(nb): d[:,b::nb]=D_[b]; e[:,b::nb]=E_[b]
    return d,e
class Two(tuple): pass
_f=lib.kern
def kern(p):
    if isinstance(p,Two): return flicker(p[0],p[1])+flicker(p[2],p[3]) if p[2]>0 else flicker(p[0],p[1])
    return _f(p)
lib.kern=kern
if __name__=='__main__':
    import sys
    for v in sys.argv[1].split(','):
        p=prep(v,30); o=load(v); M,g=rowpar(v,p); A,al,B,be=PAR[v]; NS=int(sys.argv[2]); rng=np.random.default_rng(6)
        Y=np.concatenate([o.Y]+[e@M.T for e in simrows(v,NS,rng,prepd=p)],1); d0,e0=run(o,o.Y,WH)
        print(v,'exchange ppm h^.5 per bin',(A*g).round(0),'boundaries weight x rows',(g*(M>0).sum(1)).round(1))
        for nm,sl,Bc in (('fixed exchange',(1.,),0.),('fixed exchange+common',(1.,),B)):
            d,e=fitfix(o,Y,A*g,al,Bc,be,scale=sl); S=np.stack([sc(d[1:,i:i+20],e[1:,i:i+20]) for i in range(0,Y.shape[1],20)]); m=np.median(S,1); r=d[0,20:]/e[0,20:]; z=zs(d[1:,:20],e[1:,:20])
            print('  %-22s data %.2f'%(nm,m[0]),S[0],'| sim %.2f +- %.2f P %.2f | real-transit pull rms sim %.2f | real err/white med %.2f range %.2f-%.2f | depth shift rms %.0f'%(m[1:].mean(),m[1:].std(),(m[1:]>=m[0]).mean(),np.sqrt((r**2).mean()),np.median(e[0,:20]/e0[0]),(e[0,:20]/e0[0]).min(),(e[0,:20]/e0[0]).max(),(d[0,:20]-d0[0]).std()))
            print('     rms z per bin',np.sqrt((z**2).mean(0)),flush=True)
