"""Fully separate check: emcee over ln white sigma, ln amp, ln rho, ramp rate; linear terms by wide Gaussian-free GLS in raw units"""
import numpy as np,emcee,celerite2,sys,time
from celerite2 import terms
from multiprocessing import Pool
v=sys.argv[1]; z=np.load('/scratch/imalsky/miri_err_review/'+v+'.npz'); t,Y,q0,Q,fin=[z[k] for k in ('t','Y','q0','Q','fin')]; ramp=bool(z['ramp'])
if v=='HD209458b': m=len(t)//4*4; f=lambda a:a[:m].reshape((m//4,4)+a.shape[1:]).mean(1); t,Y,q0,Q=map(f,(t,Y,q0,Q))
D=t-t[0]; n=len(t); Y=(Y-1)*1e6 if abs(Y.mean()-1)<.1 else Y*1e6
KF=(-1.3,-1,-.7,-.4,.4,.7,1,1.3); pos=[int(np.argmin(abs(fin-k))) for k in KF if np.min(abs(fin-k))<.01]
def one(a):
    b,j=a; y=Y[:,b]; s0=np.std(np.diff(y))/2**.5; gp=celerite2.GaussianProcess(terms.Matern32Term(sigma=1.,rho=1.)); C=[q0,np.ones(n),D/D[-1]]; C=C if j<0 else [Q[:,j]]+C
    def lp(p):
        ls,la,lr=p[:3]
        if not(np.log(.003*s0)<la<np.log(s0) and np.log(29/86400)<lr<0 and abs(ls-np.log(s0))<1): return -np.inf,0,0
        A=C
        if ramp:
            if not 5<p[3]<100: return -np.inf,0,0
            A=C+[np.exp(-p[3]*D)]
        A=np.stack(A,1); g=celerite2.GaussianProcess(terms.Matern32Term(sigma=np.exp(la),rho=np.exp(lr)),t=D,yerr=np.exp(ls))
        KA=g.apply_inverse(A); M=A.T@KA; w=np.linalg.solve(M,KA.T@y); r=y-A@w
        return g.log_likelihood(r)-.5*np.linalg.slogdet(M)[1],w[0],np.linalg.inv(M)[0,0]
    rng=np.random.default_rng(b*50+j+1); nw=20; p0=np.stack([np.log(s0)+.01*rng.standard_normal(nw),rng.uniform(np.log(.003*s0),np.log(s0*.5),nw),rng.uniform(-7.9,-.1,nw)]+([rng.uniform(6,99,nw)] if ramp else []),1)
    np.random.seed(b*50+j+1); S=emcee.EnsembleSampler(nw,p0.shape[1],lp,blobs_dtype=[('m',float),('v',float)],moves=[(emcee.moves.DEMove(),.6),(emcee.moves.StretchMove(),.4)]); S.run_mcmc(p0,NST); B=S.get_blobs(discard=NST//3,flat=True); return B['m'].mean(),np.sqrt(B['v'].mean()+B['m'].var())
NST=int(sys.argv[2]); T0=time.time(); jobs=[(b,j) for j in [-1]+pos for b in range(20)]
with Pool(9) as p: r=np.array(p.map(one,jobs,chunksize=1)).reshape(len(pos)+1,20,2)
d,e=r[1:,:,0],r[1:,:,1]; w=1/e**2; mu=(w*d).sum(1,keepdims=True)/w.sum(1,keepdims=True); s=np.sqrt((w*(d-mu)**2).sum(1)/19)
g=np.load('/scratch/imalsky/miri_err_review/gp_'+v+'.npz'); print(v,'MCMC steps',NST,'fake median %.2f'%np.median(s),s.round(2),'real err ppm median %.0f'%np.median(r[0,:,1]),'ratio to white fit %.2f'%np.median(r[0,:,1]/g['white only e'][0]),'| MCMC err/gp.py err: median %.3f range %.2f-%.2f; depth diff/err rms %.2f'%(np.median(r[...,1]/g['mat e']),(r[...,1]/g['mat e']).min(),(r[...,1]/g['mat e']).max(),np.sqrt(np.mean(((r[...,0]-g['mat d'])/g['mat e'])**2))),'%.0f s'%(time.time()-T0))
