from rows import *
for v in VIS:
    z=np.load('rows_'+v+'.npz'); o=load(v,1); Y=z['Y']; X=z['X']; S=z['S']; dt=np.median(np.diff(o.t))*86400; Ys=np.log(S/np.median(S,0))-np.stack([np.interp(z['W'],lam,a) for a in o.l0]); Ys=np.where(np.isfinite(Ys),Ys,0)
    print('==',v,'dt %.1f'%dt)
    for nm,A in (('opt',Y),('box',Ys)):
        for T in (dt,30,100,300,600,1200,2400):
            m=int(round(T/dt)); 
            if m<1: continue
            B,s,R=low(o,A,o.n//m); nt=len(B); dof=nt-5
            for reg,sl in (('<7.5',z['W']<7.5),('>7.5',z['W']>=7.5)):
                b=B[:,sl]/s[sl]; V=(b**2).sum(0)/dof; c=[(b[:,j:]*b[:,:b.shape[1]-j]).sum(0)/dof/np.sqrt(V[j:]*V[:len(V)-j]) for j in (1,2,3,4)]
                exc=(b**2).sum(0)/dof-1; rel=np.sqrt(np.maximum((exc*s[sl]**2),0))*1e6
                cov1=np.mean((b[:,1:]*b[:,:-1]).sum(0)/dof); print('  ',nm,'%6.0f s'%(m*dt),reg,'mean var/white %.2f  median excess ppm %.0f | corr lag1..4'%(V.mean(),np.median(rel)),np.array([np.mean(q) for q in c]),end='\n' if reg!='<7.5' else '  ||')
