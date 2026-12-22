import numpy as np, sys, os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import cmp_depth as C
te,we,se,ee,me,xe=C.load(C.EU); ts,ws,ss,es,ms,xs=C.load(C.SV)
tm=C.model_fn(te,0.118); intr=tm<1-0.5*(1-tm.min())*0.5  # deep in transit
oot=tm==1
print('n in',intr.sum(),'oot',oot.sum())
for lo,hi in ((0.86,1.2),(1.2,1.7),(1.7,2.2),(2.2,2.82)):
    c_e=(we>=lo)&(we<hi); c_s=(ws>=lo)&(ws<hi)
    fe=se[:,c_e].sum(1); fs=ss[:,c_s].sum(1)
    sky=xe['skylev'][:,c_e].sum(1)
    r=fe/fs
    print('%.2f-%.2f ratio eu/sv in/out = %.5f -> depth diff %.0f ppm ; mean flux eu %.4g sv %.4g ; eu sky summed over cols %.4g (sky/flux %.4f) ; sky in/out %.5f'%(lo,hi,r[intr].mean()/r[oot].mean(),(1-r[intr].mean()/r[oot].mean())*1e6*-1,fe.mean(),fs.mean(),sky.mean(),sky.mean()/fe.mean(),sky[intr].mean()/sky[oot].mean()))
