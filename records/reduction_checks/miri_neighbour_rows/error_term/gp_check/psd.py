import numpy as np
from scipy.signal import periodogram
np.set_printoptions(linewidth=200)
for v in ['HD209458b','WASP-107b','WASP-80b','WASP-39b','HAT-P-12b']:
    z=np.load('/scratch/imalsky/miri_err_review/'+v+'.npz'); t=z['t'];Y=z['Y'];h=(t-t[0])*24; dt=np.median(np.diff(h))*3600
    A=np.stack([np.ones_like(h),h,z['q0']]+([np.exp(-r/24*h) for r in(20,60)] if z['ramp'] else []),1); q=np.linalg.qr(A)[0]; r=Y-q@(q.T@Y)
    f,p=periodogram(r,1/dt,axis=0); hi=p[f>.4*f[-1]].mean(0); p=p/hi
    ed=np.array([1e5,7200,3600,1800,900,600,420,300,200,140,100,70,50,30,20,12]); print(v,'dt %.2f'%dt)
    for nm,s in (('<7.5',slice(0,10)),('>7.5',slice(10,20))):
        print('  ',nm,' '.join('%d-%ds:%.2f(%d)'%(b,a,p[(f>1/a)&(f<=1/b)][:,s].mean(),((f>1/a)&(f<=1/b)).sum()) for a,b in zip(ed[:-1],ed[1:]) if ((f>1/a)&(f<=1/b)).any()))
    if v=='HD209458b':
        m=p[:,:10].mean(1); o=np.argsort(m)[::-1][:8]; print('  top periods s (<7.5 mean power)',[(round(1/f[i],1),round(m[i],1)) for i in o]); c=np.corrcoef(r[:len(r)//40*40].reshape(-1,40,20).mean(1).T); print('  mean bin-bin corr at 50 s: blue %.2f red %.2f'%((c[:10,:10].sum()-10)/90,(c[10:,10:].sum()-10)/90))
