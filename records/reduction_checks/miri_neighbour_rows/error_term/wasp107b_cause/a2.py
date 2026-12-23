from rows import *
for v in VIS:
    r=rows(v); o=r.o; g=(r.w>=5)&(r.w<10)&(r.x!=352); X=r.x[g]; W=r.w[g]; F=r.F[:,g]; Y=np.log(F/np.median(F,0))
    l=np.stack([np.interp(W,lam,o.l0[i]) for i in range(0)] or [np.zeros(1)]) ; Y=Y-np.stack([np.interp(W,lam,a) for a in o.l0])
    m=max(1,int(round(600/(np.median(np.diff(o.t))*86400)))); nt=o.n//m   # 10 min blocks
    B,s,R=low(o,Y,nt); ex=(B**2).sum(0)/(nt-5)/s**2; idx=np.argsort(-ex)[:15]
    print('==',v,'n',o.n,'blocks',nt,'rows',g.sum(),'median excess var ratio %.2f mean %.2f'%(np.median(ex),ex.mean())); print('  worst rows',[(int(X[i]),round(W[i],3),round(ex[i],1),int(s[i]*1e6)) for i in idx])
    b=((W-5)/.25).astype(int); print('  mean row excess per bin',np.array([ex[b==i].mean() for i in range(20)]),'\n  max ',np.array([ex[b==i].max() for i in range(20)]))
    Z=B/s; C=Z.T@Z/nt; print('  lag corr of rows (1..6)',np.array([np.mean([C[i,i+j] for i in range(len(X)-j)]) for j in range(1,7)]),'| mean corr all',(C.sum()-np.trace(C))/(C.size-len(C)))
    u,q,w=np.linalg.svd(Z,full_matrices=False); print('  SVD power / white expect',(q[:6]**2/q.shape[0]/1).round(1),'median',np.median(q**2/nt).round(2))
    np.savez('rows_'+v+'.npz',Y=Y,X=X,W=W,cy=r.cy,sy=r.sy,sky=r.sky[:,g],F=np.median(F,0),bad=r.bad[:,g],S=r.S[:,g],err=r.err[g],t=o.t)
    print('  cy range',np.ptp(np.convolve(r.cy,np.ones(m)/m,'valid')),'rms white %.5f'%(np.std(np.diff(r.cy))/2**.5),'sy range',np.ptp(np.convolve(r.sy,np.ones(m)/m,'valid')),'peak row flux e/int',np.median(F,0).max().round(0),flush=True)
