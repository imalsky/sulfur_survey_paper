"""Claim check: power of the bin residuals in slow cosine modes, and the score after swapping modes; box extraction; decorrelation on position and width"""
from b3 import *
from scipy.fft import dct,idct
import sys
NS=40; VIS=sys.argv[1].split(",")
for v in VIS:
    o=load(v); Y=o.Y; n=o.n; p=prep(v,30); M=group(p[4],p[6]); rng=np.random.default_rng(4); sims=[e@M.T for e in simrows(v,NS,rng,prepd=p)]
    h=o.h; A=np.stack([o.q0,np.ones(n),h-h.mean()]+([np.exp(-r/24*h) for r in (20,60)] if o.ramp else []),1); q=np.linalg.qr(A)[0]
    # cosine modes made orthogonal to transit, line, ramp; between-bin rms in white units
    C=np.stack([np.cos(np.pi*k*(np.arange(n)+.5)/n) for k in range(1,13)],1); C=C-q@(q.T@C); Qc=np.linalg.qr(C)[0]
    def rmsm(Y): sg=np.std(np.diff(Y,axis=0),axis=0)/2**.5; a=Qc.T@Y/sg; return np.sqrt(a.var(1,ddof=1))
    d=rmsm(Y); s=np.array([rmsm(x) for x in sims]); 
    print('==',v,'between-bin rms of modes 1..12 (white=1): data',d,'\n   detector-noise sims mean',s.mean(0),'\n   P(sim>=data)',(s>=d).mean(0),'| rms modes 1-2 data %.2f sim %.2f +- %.2f'%(np.sqrt((d[:2]**2).mean()),np.sqrt((s[:,:2]**2).mean(1)).mean(),np.sqrt((s[:,:2]**2).mean(1)).std()))
    # share of the fake dips' power by mode
    S=lambda Y:np.median(sc(*[x[1:] for x in run(o,Y,mat(),prior=pubprior)])); 
    a=Qc.T@Y; P=[]
    for j in o.pos:
        B=np.concatenate([o.Q[:,[j]],A],1); wv=np.linalg.pinv(B)[0]; c=wv@Qc; P.append(((c[:,None]*(a-a.mean(1,keepdims=True)))**2).sum(1)/((wv@(Y-Y.mean(1,keepdims=True)))**2).sum())
    P=np.median(P,0); r=[S(Y)]
    b=a.copy(); b[[0,1,5,6]]=a[[5,6,0,1]]; r.append(S(Y+Qc@(b-a)))
    b=a.copy(); b[:2]=a[:2]/ (d[:2]/1.)[:,None]; r.append(S(Y+Qc@(b-a)))
    sw=[]; 
    for x in sims[:12]:
        ax=Qc.T@x; b=ax.copy(); b[[0,1,5,6]]=ax[[5,6,0,1]]; sw.append((S(x),S(x+Qc@(b-ax))))
    sw=np.array(sw); print('   share of fake-dip power',P.round(2),'| GP score: as is %.2f, modes 1-2 swapped with 6-7 %.2f, modes 1-2 scaled to white %.2f | sims as is %.2f, swapped %.2f'%(*r,*sw.mean(0)),flush=True)
    z=np.load('rows_'+v+'.npz'); nb=o.nb; ds=lambda a:a[:len(a)//nb*nb].reshape(len(a)//nb,nb,-1).mean(1) if nb>1 else a
    SS=z['S']; SS=np.where(np.isfinite(SS)&(SS>0),SS,np.nanmedian(SS,0)); mm=__import__('scipy.ndimage',fromlist=['x']).median_filter(SS,(21,1),mode='nearest'); sg=1.4826*np.median(abs(np.diff(SS,axis=0)),0)/2**.5; SS=np.where(abs(SS-mm)>5*sg,mm,SS)
    G=np.stack([np.where((z['W']>=5+.25*i)&(z['W']<5.25+.25*i),1.,0) for i in range(20)]); bx=np.log(SS@G.T); bx=ds(bx-np.median(bx,0)-load(v,1).l0); 
    cy=ds(z['cy'][:,None])[:,0]; sy=ds(z['sy'][:,None])[:,0]; ss=lambda a,m:np.convolve(np.pad(a-a.mean(),m,mode='reflect'),np.ones(2*m+1)/(2*m+1),'valid')
    m=max(1,int(round(300/2/(np.median(np.diff(h))*3600)))); ex=lambda L:np.stack([(a-a.mean())/a.std() for a in L],1)
    f=lambda Y,E,K,pr:np.median(sc(*[x[1:] for x in run(o,Y,K,prior=pr,extra=E)]))
    for nm,Yx,E in (('box extraction',bx,None),('position+width raw',Y,ex([cy,sy])),('position+width 5-min mean',Y,ex([ss(cy,m),ss(sy,m)])),('sky level',Y,ex([ss(np.nanmean(ds(z['sky']),1),m)])),('quadratic',Y,'q')):
        g=(lambda K,pr:np.median(sc(*[x[1:] for x in run(o,Yx,K,prior=pr,poly=2)]))) if isinstance(E,str) else (lambda K,pr:f(Yx,E,K,pr))
        print('   %-26s white %.2f GP %.2f'%(nm,g(WH,None),g(mat(),pubprior)),flush=True)
