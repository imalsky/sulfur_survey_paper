from my import *
R=rhs(Y); ix=lambda *a:[names.index(k) for k in a]
allp=[i for i in range(len(fin)) if -1.31<=fin[i]<=1.31 and abs(fin[i])>.35]
des={'base':ix('q0','one','x'),'no transit term':ix('one','x'),'quadratic':ix('q0','one','x','x2')}
print('=====',v,'n',n,'pos',fin[pos].round(1),'cadence s %.1f'%(np.median(np.diff(h))*3600),'white sample sigma ppm (max bin)',(sg.max()*1e6).round())
for dn,base in des.items():
    P_=allp if dn=='base' else pos
    F={i:fit(R,nq+i,base) for i in P_}; F0=fit(R,0,[b for b in base if b!=0])
    w=np.array([wm(F[i]) for i in P_]); s=scat(w[:,0]*sg,w[:,1]*sg); w0=wm(F0); sel=[P_.index(i) for i in pos]
    print('%-16s white: median %.2f per pos %s'%(dn,np.median(s[sel]),s[sel].round(2)))
    for k in (('gp.py','pub','wide','rho>5min','rho>.5h','rho<2h') if dn=='base' else ('gp.py','pub')):
        W=prior(k,sg); g=np.array([marg(F[i],W)[:2] for i in P_]); sG=scat(g[:,0]*sg,g[:,1]*sg); g0=marg(F0,W); sh=(g0[0]-w0[0])*sg*1e6
        print('   GP %-9s median %.2f per pos %s | real err ratio %.2f, err %.0f | shift rms %.0f mean %+.0f max %.0f ppm, max shift/white err %.2f'%(k,np.median(sG[sel]),sG[sel].round(2),np.median(g0[1]/w0[1]),np.median(g0[1]*sg)*1e6,sh.std(),sh.mean(),abs(sh).max(),(abs(sh)/(w0[1]*sg*1e6)).max()))
        if dn=='base' and k in('gp.py','pub'):
            c=abs(fin[P_])>.95; print('      all %d positions: median %.2f (white %.2f); |k|>=1: %.2f (white %.2f); .4-.9: %.2f (white %.2f)'%(len(P_),np.median(sG),np.median(s),np.median(sG[c]),np.median(s[c]),np.median(sG[np.logical_not(c)]),np.median(s[np.logical_not(c)])))
    if dn=='base':
        P=marg(F0,prior('gp.py',sg))[2]; pr=P.sum((1,2)); pa=P.sum((0,2)); L=F0[2]
        print('   rho h',np.array([RHO[np.searchsorted(np.cumsum(pr[:,i]),.5)] for i in range(20)]).round(3),'\n   P(rho<5min)',P[RHO<5/60].sum((0,1,2)).round(2),'\n   amp ppm',np.round([AMP[np.searchsorted(np.cumsum(pa[:,i]),.5)]*sg[i]*1e6 for i in range(20)]))
        print('   lnL gain best GP over white',(L.max((0,1,2))-L[0,0].max(0)).round(1)); np.savez('post_'+v+'.npz',P=P)
print('%.0f s'%(time.time()-T0))
