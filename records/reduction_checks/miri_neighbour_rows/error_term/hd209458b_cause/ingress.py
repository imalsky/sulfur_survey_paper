"""Is the HD209458b slow excess an ingress misfit? White curve (390 s terms in the model): best mid-transit shift, a/R*, inclination, limb darkening; and what is left."""
import sys; sys.path.insert(0,'/scratch/imalsky/miri_err_review')
from rl import load, shape
from lib import *; from gplib import Visit, tbin
np.set_printoptions(linewidth=220,suppress=True)
for v in (sys.argv[1:] or VIS):
    L=load(v); o=Visit(v); b=o.b; t=b['t']; D0=float(b['D0']); Y=o.Yn*1e6; w=1/sptp(Y)**2; w/=w.sum(); wl=Y@w; s=sptp(wl); H=o.C0[:,o.name['per']]
    lc=lambda dt=0,da=0,di=0,du=(0,0):(lambda orb,u:shape(L,6.9,t,D0,shift=dt/86400,orb=orb,u=u)[1]*1e6)({'a':L['orb']['a']+da,'inc':L['orb']['inc']+di},[np.interp(6.9,L['ldw'],L['ld'][:,j])+du[j] for j in (0,1)])
    l0=lc(); G=dict(dt=(lc(5)-lc(-5))/10,da=(lc(da=.02)-lc(da=-.02))/.04,di=(lc(di=.02)-lc(di=-.02))/.04,u1=(lc(du=(.02,0))-lc(du=(-.02,0)))/.04)
    A=np.c_[base(v,b),H]; print('=====',v,'orbit',{k:round(float(x),5) for k,x in L['orb'].items()},'u',[np.interp(6.9,L['ldw'],L['ld'][:,j]).round(3) for j in (0,1)])
    n=len(wl); c0=(resid(A,wl[:,None])**2).sum()/s**2; 
    def test(cols,A=A):
        X=np.c_[tuple(G[k] for k in cols)+(A,)]; sc=np.sqrt((X**2).mean(0)); N=np.linalg.pinv(X/sc)/sc[:,None]; p=N@wl; r=wl-X@p; return p[:len(cols)],s*np.sqrt((N**2).sum(1))[:len(cols)],c0-(r@r)/s**2,r
    _,_,_,r0=test(()) if False else (0,0,0,resid(A,wl[:,None])[:,0])
    for cols in (('dt',),('da',),('di',),('u1',),('dt','u1')):
        p,e,d,r=test(cols); print('  %-10s'%'+'.join(cols),' '.join('%.4g +- %.2g'%x for x in zip(p,e)),' dchi2 %.0f'%d)
    p,e,d,r=test(('dt',)); tb,(R0,R1b),c=tbin(o.tn,[r0[:,None],r[:,None]],390.); q=s/np.sqrt(np.median(c)); print('  390 s residuals over error, chi2/n: fixed orbit %.2f, free mid-transit %.2f'%((R0**2).mean()/q**2,(R1b**2).mean()/q**2)); 
    if v=='HD209458b': print('   h   ',(tb/3600).round(2),'\n  fixed',(R0[:,0]/q).round(1),'\n  free ',(R1b[:,0]/q).round(1))
    # each bin on its own
    X=np.c_[G['dt'],A]; sc=np.sqrt((X**2).mean(0)); N=np.linalg.pinv(X/sc)/sc[:,None]; pb=N[0]@Y; eb=sptp(Y)*np.sqrt(N[0]@N[0]); m=(pb/eb**2).sum()/(1/eb**2).sum(); print('  shift per bin s',pb.round(1),'+-',eb.round(1),' weighted mean %.1f, chi2/19 about it %.2f'%(m,(((pb-m)/eb)**2).sum()/19))
    dp=lambda X:(lambda sc:(np.linalg.pinv(X/sc)/sc[:,None]))(np.sqrt((X**2).mean(0))); i0=1 if not b['ramp'] else 1
    k=[j for j in range(A.shape[1]) if np.allclose(A[:,j],b['q0'])][0]; print('  depth change of the white curve when mid-transit is freed %.0f ppm, error %.0f -> %.0f'%((dp(X)[k+1]-dp(A)[k])@wl*1.0,s*np.sqrt((dp(A)[k]**2).sum()),s*np.sqrt((dp(X)[k+1]**2).sum())))
    np.save('ddt_%s.npy'%v,G['dt'])
