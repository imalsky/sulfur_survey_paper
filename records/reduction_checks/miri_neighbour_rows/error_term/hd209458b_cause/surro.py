"""Noise with the measured power spectrum of each visit (own and shared part per period band, calibrated on white noise put through the same fit), 60 s bins.
How low can the fake-dip ratio of the GP go by chance, and are the real-transit errors right? surro.py VISIT"""
import sys; from gplib import *
np.set_printoptions(linewidth=200,suppress=True)
v=sys.argv[1]; NS=int(sys.argv[2]) if len(sys.argv)>2 else 200; o=Visit(v,60.); rng=np.random.default_rng(7); t=o.t; n=len(t); dt=60.; Gd=tbin(o.tn,[np.load('ddt_%s.npy'%v)[:,None]*1e-6],60.)[1][0][:,0]
J=[j for j in range(len(o.fin)) if abs(o.fin[j])>.35]; ip=[J.index(j) for j in o.pos]
slot=np.round((t-t[0])/dt).astype(int); N=slot[-1]+1; A=np.c_[o.X[:,:3],Gd/np.std(Gd)] if not o.ramp else np.c_[o.X[:,:3],Gd/np.std(Gd),np.stack([np.exp(-r*t/86400) for r in (5,20,100)],1)]
bd=[(1500,1e6),(800,1500),(450,800),(330,450),(220,330),(120,220)]
f=np.fft.rfftfreq(N,dt)[1:]; T=1/f; K=[(T>=a)&(T<b) for a,b in bd]
def spec(Y):
    R=resid(A,Y); Z=np.zeros((N,Y.shape[1])); Z[slot]=R; return np.fft.rfft(Z,axis=0)[1:]/np.sqrt(n)
cal=np.array([(abs(spec(rng.standard_normal((n,2000))))**2)[k].mean() for k in K])
F=spec(o.Y); grp=np.repeat(np.arange(4),5); sg=o.sg*1e6
# the level of point-to-point noise is the unit; excess per band
tot=np.array([[ (abs(F[k][:,grp==g])**2).mean()/c for g in range(4)] for k,c in zip(K,cal)]); wt=np.outer(1/sg,1/sg)*(1-np.eye(20))
sh=np.array([(np.real(F[k].conj().T@F[k])/k.sum()/c*np.outer(sg,sg)*wt**2*(sg.mean()**0)).sum()/(wt**2).sum() for k,c in zip(K,cal)])   # ppm^2, common to all bins
sh=np.maximum(sh,0); ex=np.maximum(tot-1,0); own=np.maximum(ex-np.array([[ (sh[i]/sg[grp==g]**2).mean() for g in range(4)] for i in range(len(bd))]),0)
print('=====',v,'n',n,'positions',len(ip),'\n  bands s       ',bd,'\n  total power (unit: point-to-point noise), 4 groups of 5 bins, blue to red\n',tot.T.round(2),'\n  shared part, ppm rms-equivalent per 60 s sample',np.sqrt(sh).round(0),'\n  own excess\n',own.T.round(2))
def noise(P,m):
    """columns of noise with two-sided power P(period band) in units of white"""
    M=4*N; ff=np.fft.rfftfreq(M,dt); TT=1/np.maximum(ff,1e-12); p=np.zeros(len(ff))
    for (a,b),x in zip(bd,P): p[(TT>=a)&(TT<b)]=x
    p[TT>=bd[0][0]]=P[0]; g=(rng.standard_normal((len(ff),m))+1j*rng.standard_normal((len(ff),m)))*np.sqrt(p/2*M)[:,None]; return np.fft.irfft(g,M,axis=0)[:N][slot]
def make(own,sh,ns,shift=0):
    Y=rng.standard_normal((n,20*ns))
    for g in range(4): c=np.tile(grp==g,ns); Y[:,c]+=noise(own[:,g],c.sum())
    Y+=np.repeat(noise(sh,ns),20,1)/np.tile(sg,ns); return Y+shift*Gd[:,None]/np.tile(o.sg,ns)
def marg_shared(o,j,reg=()):
    """one length for all 20 bins of a set, each bin its own amplitude"""
    sg_=np.tile(o.sg,o.nY//20); tg=0 if j is None else o.nq+j; c0=[tg]+([0] if j is not None else [])+[1,2]+sum((o.name[r] for r in reg),[]); a,s2,L=[],[],[]
    for k in range(len(o.gp)-1):
        G=o.G[k]; b,yy=o.R[k]
        for q in range(len(RT) if o.ramp else 1):
            c=c0+([o.nr+q] if o.ramp else []); M=np.linalg.cholesky(G[np.ix_(c,c)]); Mi=np.linalg.inv(M); u=Mi@b[c]; rss=yy-(u*u).sum(0); nu=len(o.t)-len(c); a.append(Mi[:,0]@u); s2.append((Mi[:,0]**2).sum()*rss/nu); L.append(-nu/2*np.log(rss)-o.ld[k]/2-np.log(np.diag(M)).sum())
    a,s2,L=(np.array(z).reshape(len(RHO),len(AMP),-1,o.nY) for z in (a,s2,L)); lv=2*(np.log(AMP)[:,None]+np.log(sg_)); L=L+np.where((lv<-22)|(lv>-8),-np.inf,0)[None,:,None]; mx=L.max((0,1,2)); p=np.exp(L-mx); E=np.log(p.sum((1,2)))
    S=E.reshape(len(RHO),-1,20).sum(2); W=np.exp(S-S.max(0)); W/=W.sum(0); q=p/p.sum((1,2),keepdims=True)*np.repeat(W,20,1)[:,None,None]
    m=(q*a).sum((0,1,2)); e=np.sqrt((q*(s2+(a-m)**2)).sum((0,1,2))); fz=sg_/o.sc[tg]*1e6; return m*fz,e*fz,W
def go(tag,Y,data=None):
    o.rhs(Y); ns=Y.shape[1]//20; out={}
    for nm,fn in (('white',lambda j:o.fit(j,white=True)),('GP per bin',lambda j:o.fit(j)),('GP one length',lambda j:marg_shared(o,j)[:2])):
        D=np.array([fn(j) for j in o.pos]); q=np.median(ratio(D[:,0].reshape(-1,ns,20),D[:,1].reshape(-1,ns,20)),0); r=fn(None); out[nm]=(q,r[0],r[1])
        if data is None: d0=r
        s='  %-34s %-14s ratio %.2f'%(tag,nm,np.median(q))
        if data is not None:
            x=data[nm][0][0]; z=(r[0]/r[1]).reshape(ns,20); rel=(z-0); m=(r[0]/r[1]**2).reshape(ns,20).sum(1)/(1/r[1]**2).reshape(ns,20).sum(1); y=(r[0].reshape(ns,20)-m[:,None])/r[1].reshape(ns,20)
            s+=' [16-84%%: %.2f-%.2f] P(<= data %.2f) %.3f | real transit: error rms/quoted, absolute %.2f, bin-to-bin %.2f; quoted %.0f ppm, true rms %.0f'%(*np.percentile(q,[16,84]),x,(q<=x+1e-9).mean(),np.sqrt((z**2).mean()),np.sqrt((y**2).sum()/ns/19),np.median(r[1]),np.sqrt(np.median((r[0]**2).reshape(ns,20).mean(0))))
        else: s+=' | real err %.0f ppm'%np.median(r[1])
        print(s,flush=True)
    return out
dat=go('data',o.Y.copy()); go('white noise only',make(own*0,sh*0,NS),dat); go('measured spectrum',make(own,sh,NS),dat); go('measured spectrum, none shared',make(ex,sh*0,NS),dat)
b390=np.array([1,1,1,0,1,0.]); go('measured, 390/195 s band out',make(own*b390[:,None],sh*b390,NS),dat)
if v=='HD209458b':
    go('measured + 8.5 s ingress shift',make(own,sh,NS,8.5),dat); only=np.array([0,0,0,1,0,1.]); go('white + 390/195 s band only',make(own*only[:,None],sh*only,NS),dat); lo=np.array([1.,0,0,0,0,0]); go('white + >1500 s only',make(own*lo[:,None],sh*lo,NS),dat)
