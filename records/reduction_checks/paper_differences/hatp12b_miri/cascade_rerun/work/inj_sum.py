import json,numpy as np,score as S,os
from lev import lev
W=S.W+'/work'; J=json.load(open(W+'/inject.json'))
for n in J:
    for t in('F1','F2','C6'):
        if os.path.exists(f'{W}/res/I_{n}_{t}.npz'):
            try: d,e,_,_=S.load(f'I_{n}_{t}'); l,sl,es=lev(S.pw,d-18300,e); print('%-9s CASCADe %s | 5.2-7 %5.0f+-%3.0f  7-9 %5.0f+-%3.0f  9-10 %5.0f+-%3.0f | slope %5.0f+-%3.0f | n bins %d'%(n,t,*l[0],*l[1],*l[2],sl,es,np.isfinite(d).sum()))
            except Exception as x: print(n,t,repr(x))
