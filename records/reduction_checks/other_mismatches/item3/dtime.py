import os, sys, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import cmp_depth as C
te,we,se,ee,me,xe=C.load(C.EU); ts,ws,ss,es,ms,xs=C.load(C.SV)
d=np.load(HERE+'/bgvar_flux.npz')
tm=C.model_fn(te,0.118); intr=tm<1-0.0145*0.9; oot=tm==1
print('n in',intr.sum(),'oot',oot.sum())
for lo,hi in ((0.86,1.2),(1.2,1.7),(1.7,2.1),(2.1,2.5),(2.5,2.82)):
    good=(we>=lo)&(we<hi)&np.all(np.isfinite(se),0); goods=(ws>=lo)&(ws<hi)&np.all(np.isfinite(ss),0)&np.all(ms==0,0)
    fs=ss[:,goods].sum(1); n=good.sum()
    out=[]
    for v in ('none','stsci_model','mean'):
        dl=(d['flux_'+v][:,good].sum(1)-fs)/(n*35)
        out.append('%s: oot %.3f in %.3f (in-oot %.3f) /pix'%(v,dl[oot].mean(),dl[intr].mean(),dl[intr].mean()-dl[oot].mean()))
    print('%.2f-%.2f ncol_e %d ncol_s %d  '%(lo,hi,n,goods.sum())+' | '.join(out))
