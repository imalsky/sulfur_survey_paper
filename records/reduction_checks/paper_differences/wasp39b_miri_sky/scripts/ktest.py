"""Light that does not dim, from the transit itself: per column, drop A = d (P - k E); E = sky shape of the blanks x this visit's sky. In each geometry."""
import warnings; warnings.filterwarnings('ignore')
from lib import *
import batman
from size import line
X=np.load(R/'clean.npy').astype('f4'); keep=np.arange(9,len(T)); t=T[keep]; p=batman.TransitParams(); p.t0,p.per,p.a,p.inc,p.ecc,p.w,p.limb_dark,p.rp,p.u=59791.1120684+49*4.0552842,4.0552842,11.39,87.7369,0,90,'quadratic',.1455,[.077,.089]
D=1-batman.TransitModel(p,t).light_curve(p); D/=.1455**2; x=t-t.mean(); A=np.c_[D,np.ones(len(t)),x,np.exp(-30*(t-t[0]))]; H=np.linalg.pinv(A); rng=np.random.default_rng(5); L=75; n=len(t)
IDX=[np.concatenate([np.arange(a,a+L) for a in rng.integers(0,n-L+1,n//L+1)])[:n] for _ in range(300)]
def shapes(G):
    f=lambda tag:(lambda s:(s-G.background(s))/np.nanmean(G.background(s)[:,31:41],1)[:,None])(fill(blank(tag,G.flat)[0])); return line(np.array([f(t_) for t_ in CODE]))[0],f('jw02783002001')
med=np.load(R/'med.npy'); static=np.isnan(X).all(0); BANDS5=[(5,6),(6,7),(7,8),(8,9),(9,10)]
for G in geos():
    Y=X[keep]*(1 if G.flat else FLAT.astype('f4')); b=np.stack([G.background(y.astype(float)) for y in Y]).astype('f4'); lev=np.median(b[:,:,31:41].mean(2),0); Y-=b; co=np.tensordot(H,np.nan_to_num(Y),axes=(1,0)); e7,eo=shapes(G)
    print('\n==',G.name); res=np.empty(Y.shape,'f4')
    for a in range(0,254,50): res[:,a:a+50]=np.nan_to_num(Y[:,a:a+50])-np.tensordot(A,co[:,a:a+50],axes=(1,0))
    def run(lab,E,IN,terms,add=0.,show=True):
        out=[]
        for lo,hi in BANDS5:
            r=rows(lo,hi); P=co[1][r]+add*E[r]; am=-co[0][r]; full=P+lev[r][:,None]*np.ones(72); lap=np.zeros_like(P); s_=P*full; lap[:,1:-1]=s_[:,2:]-2*s_[:,1:-1]+s_[:,:-2]; grad=np.gradient(P,axis=1); bad=static[r]; bad=bad|np.roll(bad,1,1)|np.roll(bad,-1,1)
            g=np.logical_not(bad[:,IN]); q=[P[:,IN][g],-E[r][:,IN][g]]; q+=[(lap[:,IN][g]/abs(lap).max()*P.max())] if 'lap' in terms else []; q+=[grad[:,IN][g]] if 'odd' in terms else []; Q=np.stack(q,1); y=am[:,IN][g]; rs=res[:,r][:,:,IN][:,g].astype(float); w=1/rs.var(0); M=np.linalg.solve((Q*w[:,None]).T@Q,(Q*w[:,None]).T); v=M@y; ch=(((y-Q@v)**2*w).sum()/((H[0]**2).sum())); z=rs@M.T; z-=z.mean(0); bs=np.array([-(H[0][:,None]*z[j]).sum(0) for j in IDX]); k=v[1]/v[0]; out.append((k,((bs[:,1]-k*bs[:,0])/v[0]).std(),ch,len(y),v[0]*1e6))
        o=np.array(out); w=1/o[1:,1]**2; k=(o[1:,0]*w).sum()/w.sum()
        if show: print('  %-46s'%lab,' '.join('%+.2f+-%.2f'%(a,b_) for a,b_ in o[:,:2]),'| 6-10 um k %+.2f +- %.2f, band chi2 %.1f/3, pixel chi2 %.0f/%d'%(k,w.sum()**-.5,(((o[1:,0]-k)**2)*w).sum(),o[1:,2].sum(),o[1:,3].sum()))
        return k
    E=e7*lev[:,None]; C=np.arange(72); c=(C>=28)&(C<=44); n_=(C>=31)&(C<=41)
    run('PRIMARY 28-44, spreading term',E,c,['lap']); run('  no spreading term',E,c,[]); run('  spreading + trace shift',E,c,['lap','odd']); run('  columns 31-41, spreading',E,n_,['lap']); run('  shape of obs 2 only',eo*lev[:,None],c,['lap']); print('  known light E added: k changes by %+.3f'%(run('',E,c,['lap'],1.,False)-run('',E,c,['lap'],0.,False)))
    m=E.copy(); m[:,1:72]=E[:,1:72][:,::-1]; run('  WRONG: mirrored about column 36',m,c,['lap']); w_=(C>=26)&(C<=46)&((C<=32)|(C>=40)); run('  wings only (26-32, 40-46), no spreading',E,w_,[])
