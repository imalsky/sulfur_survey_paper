import numpy as np
from exc import clipv, hp
from cc import prep
G=.9452
V=["HD189733b_F322W2","HD209458b_F322W2","HD209458b_F444W"]; D={}
for v in V:
    q=np.load(f"lin_{v}.npz"); z,ys,s,g=prep(v,41); nv=(s/1e4)**2*G; yl,yf=q['yl'],q['yf']; c=yl-yf; g=g&clipv(yl)&clipv(yf)&clipv(c); D[v]=(q['x'],yl,c,nv,g,q['saved'])
    w=1/(nv+.15); w=w*g; m=lambda a:(w*a).sum()/w.sum()/G; e=lambda a:(w**2*(a-m(a)*G)**2).sum()**.5/w.sum()/G
    b=(w*yf*c).sum()/(w*c*c).sum(); r=(w*yl*c).sum()/(w*c*c).sum(); er=(w*c*c).sum()**-.5
    wsc=lambda a:(w*a).sum()/w.sum()
    print(f"{v}: n {g.sum()} excess: linearised {m(yl**2-nv):.3f}+-{e(yl**2-nv):.3f}, saved {m(q['saved']**2-nv):.3f}, flat coefficients {m(yf**2-nv):.3f}; ref pixel term c var {m(c*c):.3f}; slope of linearised depth on c {r:+.3f}+-{er:.3f} (z {r/er:.1f}); cov(lin,c)=implied ref error var {m(yl*c):+.3f}+-{e(yl*c):.3f}; saved on c {(w*q['saved']*c).sum()/(w*c*c).sum():+.3f}; excess after removing slope*c {m((yl-r*c)**2-nv):.3f}")
    sh=[(w*yl*np.roll(c,k)).sum()/(w*c*c).sum()/er for k in list(range(-200,-4))+list(range(5,200))]; print("    null z of shifted c: sd %.2f max %.1f"%(np.std(sh),np.max(np.abs(sh))))
for a,b in ((0,1),(0,2),(1,2)):
    A,B=D[V[a]],D[V[b]]; k,i,j=np.intersect1d(A[0],B[0],return_indices=True); g=A[4][i]&B[4][j]; i,j=i[g],j[g]; w=1/((A[3][i]+.15)*(B[3][j]+.15))
    def cv(x,y): m=(w*x*y).sum()/w.sum(); return m/G,((w*(x*y-m))**2).sum()**.5/w.sum()/G
    x,y,cx,cy=A[1][i],B[1][j],A[2][i],B[2][j]; rx=(w*x*cx).sum()/(w*cx*cx).sum(); ry=(w*y*cy).sum()/(w*cy*cy).sum()
    print(V[a],V[b],len(k),"cov lin %.3f+-%.3f"%cv(x,y),"corr of c %.2f"%np.corrcoef(cx,cy)[0,1],"cov after removing c %.3f+-%.3f"%cv(x-rx*cx,y-ry*cy),"cross: depth A on c of B %.3f+-%.3f"%cv(x,cy))
