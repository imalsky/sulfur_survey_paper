"""Light curves of the visit in the three geometries, plain; and the leftover's light curve for every blank. Compared with the record's."""
import warnings; warnings.filterwarnings('ignore')
from lib import *
import h5py
from scipy.ndimage import median_filter
X=np.load(R/'cube.npy').astype('f4'); n=len(X); static=np.isnan(X).mean(0)>.5; out=0
for r in range(254):                    # outliers in time: 5 sigma from the running median, replaced by it
    y=X[:,r]; md=median_filter(np.where(np.isnan(y),np.nanmedian(y,0),y),size=(21,1),mode='nearest'); d=y-md; s=1.4826*np.nanmedian(abs(d),0); bad=np.isnan(y)|(abs(d)>5*s); out+=(bad&np.logical_not(static[r])).sum(); X[:,r]=np.where(bad,md,y)
X[:,static]=np.nan; print('replaced %.3f %% of samples; static dead pixels in columns 31-41: %d'%(100*out/X.size,static[:,31:42].sum()))
np.save(R/'clean.npy',X)
TAGS=sorted(set(LONG+CODE)); Q={}
for G in geos():
    m=np.load(R/'med.npy'); m=np.where(static,np.nan,m); m=m if G.flat else m*FLAT; cen=np.load(R/f'geo_{G.name[:3]}.npz')['cen']; G.setup(m,cen)
    F=np.empty((n,254)); B=np.empty((n,254))
    for a in range(0,n,100): x=X[a:a+100].astype(float); F[a:a+100],B[a:a+100]=G.extract(x if G.flat else x*FLAT)
    ex=np.array([G.excess(blank(t,G.flat)[0]) for t in TAGS]); ch=[rows(e,e+.25) for e in EDGES[:-1]]
    lc=np.array([F[:,c].mean(1) for c in ch]); lk=np.array([[(B[:,c]*np.nan_to_num(e[c])).mean(1) for c in ch] for e in ex]); bg=np.array([B[:,c].mean(1) for c in ch])
    np.savez(R/f'lc_{G.name[:3]}.npz',lc=lc,leak=lk,bg=bg,t=T,tags=TAGS); Q[G.name]=lc
    print(G.name,'rows per channel',[len(c) for c in ch][:6],'... background change over the visit %.2f %%'%(100*(np.median(B[-200:,rows(8,9)])/np.median(B[200:400,rows(8,9)])-1)))
f=lambda n_:glob.glob(str(W/'rec/Figure1*'/(n_+'_reduction*')))[0]
def load(k):
    with h5py.File(f(k)) as h:
        t=h['time'][:]
        if k=='Tiberius': return t+(T[-1]-t[-1]),h['wb_flux'][:],h['wb_flux_error'][:],h['wb_best_fit_model'][:]
        return t+(T[-1]-t[-1]),*[np.array([h[f'{q}_{i:04d}'][:] for i in range(28)]) for q in('f','fe','model')]
rec={k:load(k) for k in Q}; np.savez(R/'rec_lc.npz',**{f'{k[:3]}_{a}':v for k,x in rec.items() for a,v in zip('tfem',x)})
for k,(t,y,e,mo) in rec.items():
    i=np.abs(T[None]-t[:,None]).argmin(1); print('\n==',k,'n',len(t),'first integration used',i[0],'max time mismatch %.2f s'%(abs(T[i]-t).max()*86400)); a=[]
    for c in range(len(y)):
        o=Q[k][c][i]; g=np.isfinite(y[c])&(e[c]<np.nanmedian(e[c])*5); o=o/np.median(o[g]); y_=y[c]/np.median(y[c][g]); d=o[g]-y_[g]; er=np.nanmedian(e[c][g]/np.median(y[c][g])); b=len(d)//20*20; dd=d[:b].reshape(-1,20).mean(1)
        a.append((1.4826*np.median(abs(d-np.median(d)))*1e6,er*1e6,dd.std()*1e6,er*1e6/20**.5,np.corrcoef(np.diff(o[g]),np.diff(y_[g]))[0,1]))
    a=np.array(a)
    for lab,s in(('5-10 um',slice(0,20)),('10-12 um',slice(20,28))): print('  %s: difference per point %.0f ppm (their error %.0f), in 20-point means %.0f (error %.0f), correlation of point-to-point noise %.2f'%(lab,*np.median(a[s],0)))
t,y,e,mo=rec['Eureka!']; i=np.abs(T[None]-t[:,None]).argmin(1); ra=np.array([np.nanmedian(Q['Eureka!'][c][i]*E_PER_DN/y[c]) for c in range(28)]); lk=np.load(R/'lc_Eur.npz'); K=np.median(lk['leak'],0)[:,i].mean(1)/Q['Eureka!'][:,i].mean(1)
np.set_printoptions(linewidth=200,precision=4,suppress=True); print('\nP3 absolute level, plain ours over the record Eureka!, per channel, over its 5-7 um median:\n',ra/np.median(ra[:8]),'\nratio expected if the record had removed the leftover:\n',(1/(1-K))/np.median((1/(1-K))[:8]))
