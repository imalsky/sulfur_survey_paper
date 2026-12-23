from mapA import *
# WASP-80b with the published recipe's ingredients: rows 389,352 masked, trace position and width as regressors, Matern-3/2 GP (GLS, amplitude by REML per bin)
v=load('WASP-80b')
with h5py.File(glob.glob(R+'WASP-80b_MIRI_LRS/mirimage/Stage3/*/*/*SpecData.h5')[0]) as h: cy=h['centroid_y'][:].astype(float);cs=h['centroid_sy'][:].astype(float)
for a_,b_ in [(59846.202213,59846.207459),(59846.227504,59846.255334)]: v.use&=np.logical_not((v.tm>=a_)&(v.tm<=b_))
p=pd.read_csv(B+'WASP-80b/MIRI_LRS_Triantafillides.csv',index_col=0);p=p[p.wave_hig<=10.3].reset_index(drop=True)
tt=v.tm[v.use];u=v.use;reg=[pd.Series(c).rolling(41,center=True,min_periods=5).median().values[u] for c in (cy,cs)];reg=[(c-c.mean())/c.std() for c in reg]
IX=np.array_split(np.arange(u.sum()),260);mb=lambda a:np.array([np.nanmean(a[i]) for i in IX]);tb=mb(tt);dT=abs(tb[:,None]-tb[None])*24
def one(k):
    cols=[int(np.flatnonzero(v.x==r)[0]) for r in k];y=bincurve(v,cols)[u];g=clip(y);y=np.where(g,y,np.nan);y=y/np.nanmedian(y[-900:]);s=1.4826*np.nanmedian(abs(np.diff(y)))/2**.5/np.sqrt(len(tt)/260)
    T,D=shape(v,tt,v.ld[int(np.argmin(abs(.5*(v.lo+v.hi)-v.w[cols].mean())))]);yb=mb(y);x=tb-tb.mean();tau=tb-tb[0];Tb,Db=mb(T),mb(D);best=[]
    for r1 in (5,15,50):
        A=np.stack([Db,Tb,Tb*x,Tb*np.exp(-r1*tau),mb(reg[0]),mb(reg[1])],1)
        for l in (.15,.5,1.5):
            q=np.sqrt(3)*dT/l;K=(1+q)*np.exp(-q)
            def f(la):
                C=s*s*(np.exp(2*la)*K+1.05*np.eye(len(tb)));L=cho_factor(C,lower=True);W=cho_solve(L,A);M=np.linalg.inv(A.T@W);b=M@(W.T@yb);r=yb-A@b;return .5*r@cho_solve(L,r)+np.log(np.diag(L[0])).sum()-.5*np.linalg.slogdet(M)[1],b[0],M[0,0]
            for la in np.arange(-3,1.1,.5): best.append(f(la))
    b=np.array(best);w=np.exp(-(b[:,0]-b[:,0].min()));w/=w.sum();m=w@b[:,1];return k,(m+v.o['rp']**2)*1e6,np.sqrt(w@(b[:,2]+(b[:,1]-m)**2))*1e6
if __name__=='__main__':
    K={}
    for f in FR:
        lo,hi=row_edges(v,p.wave_low.values,f),row_edges(v,p.wave_hig.values,f);K[f]=[tuple(sorted(int(r) for r in v.x if hi[j]<r<=lo[j] and r not in(352,389))) for j in range(len(p))]
    with Pool(12) as P: Z={a[0]:a[1:] for a in P.map(one,sorted({k for q in K.values() for k in q}),chunksize=4)}
    d=p['rp/rs'].values**2*1e6;e=p['rp/rs'].values*(p['rp/rs_err_low']+p['rp/rs_err_hih']).values*1e6;x=p.wave.values;ok=x<10.2
    print('published err',e.round(0)[:12],'mine 0006',np.array([Z[k][1] for k in K[0.]]).round(0)[:12],'mine 0009',np.array([Z[k][1] for k in K[1.]]).round(0)[:12])
    for f in FR:
        o=np.array([Z[k] for k in K[f]]);res=[]
        for S in (np.hypot(o[:,1],e),np.full(len(x),100.)):
            A=np.stack([np.ones(len(x)),x-7.5],1)/S[:,None];r=(o[:,0]-d)/S;r=r-A@np.linalg.lstsq(A,r,rcond=None)[0];res.append((np.sum(r**2),np.std(r*S)))
        print('f %.2f chi2 %.1f rms %.0f | err corr (log) %.3f, scatter of log err ratio %.3f'%(f,res[0][0],res[1][1],np.corrcoef(np.log(o[:,1]),np.log(e))[0,1],np.std(np.log(e/o[:,1]))))
