"""Depth to add per reduction from the blanks' fit in 1/groups, per bin and band, on own and published curves; obs 2 as an outside test."""
import warnings; warnings.filterwarnings('ignore')
from lib import *
import sys, h5py, csv
NG={t:blank(t)[1] for t in CODE}; inv=np.array([1/NG[t] for t in CODE]); X=np.c_[np.ones(7),inv-1/100]; C=np.linalg.inv(X.T@X)
def line(v):
    """v [7, ...] -> value at 100 groups, departures scaled to one new exposure (as miri_sky.sky_excess)"""
    a=np.tensordot(C@X.T,v,axes=(1,0)); return a[0],(v-np.tensordot(X,a,axes=(1,0)))*np.sqrt((1+C[0,0])/5)
if __name__=='__main__':
    # P9: the module itself against this code, our geometry
    sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline'); import miri_sky as ms
    med=np.load(R/'med.npy'); g=np.load(R/'geo_Eur.npz'); G=Geo('ours',np.r_[11:25,49:60],0,True).setup(med,g['cen']); F,B=G.extract(med); r_=np.arange(140,394); m=ms.sky_excess(100,r_,np.arange(11,60),25,11,ms.BLANK_SKIES); e,_=line(np.array([G.excess(blank(t)[0]) for t in CODE])); eo=G.excess(blank('jw02783002001')[0])
    km=(G.w[:,11:60]*m.correction.T).sum(1)*B; out=lambda K:[round(1e6*.0211*np.nansum(K[rows(*b,WL)])/np.nansum((F-K)[rows(*b,WL)])) for b in BANDS]
    print('P9 names agree:',sorted(q[:13] for q in m.names)==sorted(CODE),'\n  module map, our weights',out(km),'\n  this code             ',out(e*B),'\n  obs 2 alone           ',out(eo*B))
    pub={}; 
    for k,n in(('Eur','Eureka!-wasp'),('SPA','SPARTA-wasp'),('Tib','Tiberius-wasp')):
        with h5py.File(glob.glob(str(W/f'rec/Figure2*/spectra/{n}*'))[0]) as h: w,d,s=(h[a][:].ravel() for a in('wavelength','dppm','dppm_error'))
        o=np.argsort(w); pub[k]=(w[o],d[o],s[o])
    tab=[]
    for k in('Eur','SPA','Tib'):
        z=np.load(R/f'fit_{k}.npz'); T_=list(z['tags']); i=[T_.index(t) for t in CODE]; o2=T_.index('jw02783002001'); lo=[T_.index(t) for t in LONG]; w,d,s=pub[k]; n=len(w); res={}
        for lab,a in(('own','blank'),('theirs','recblank')):
            v=z[a][:,i].T; res[lab]=line(v)
        a,D=res['theirs']; err=np.sqrt((D**2).sum(0)); print('\n==',k,' bin | published +- err | our refit of their curve - published | add (own curves) | add (their curves) +- error | obs 2 | long 9 mean | add / published error')
        for c in range(n):
            print('  %6.3f %6.0f +- %4.0f | %+5.0f | %+4.0f | %+4.0f +- %3.0f | %+4.0f | %+4.0f | %.2f'%(w[c],d[c],s[c],z['rec'][c]-d[c],res['own'][0][c],a[c],err[c],z['recblank'][c,o2],z['recblank'][c,lo].mean(),a[c]/s[c])); tab.append((k,w[c],d[c],s[c],z['rec'][c],res['own'][0][c],a[c],err[c],z['recblank'][c,o2]))
        q=(z['rec'][:20]-d[:20]); print('  refit - published, 5-10 um: mean %+.0f rms %.0f ppm, median |.|/err %.2f; own plain - published mean %+.0f rms %.0f, median %.2f'%(q.mean(),q.std(),np.median(abs(q)/s[:20]),(z['own'][:20]-d[:20]).mean(),(z['own'][:20]-d[:20]).std(),np.median(abs(z['own'][:20]-d[:20])/s[:20])))
        bv=[];bD=[]
        for b in range(7):
            j=np.arange(4*b,min(4*b+4,n)); 
            if len(j)==0: continue
            dv=D[:,j].mean(1); e_=np.sqrt((dv**2).sum()); ob=z['recblank'][j,o2].mean(); bv.append(ob-a[j].mean()); bD.append(dv); ps=np.sqrt((s[j]**2).sum())/len(j)
            print('  %2d-%2d um add %+4.0f +- %3.0f (own curves %+4.0f) | obs 2 %+4.0f, long 9 %+4.0f | published band error %3.0f, ratio %.2f'%(5+b,6+b,a[j].mean(),e_,res['own'][0][j].mean(),ob,z['recblank'][j][:,lo].mean(),ps,a[j].mean()/ps))
        bv=np.array(bv[:5]); bD=np.array(bD[:5]); print('  obs 2 minus fit, 5 bands, in one-exposure errors:',np.round(bv/np.sqrt((bD**2).sum(1)),2))
        S=lambda x,idx:x[...,idx].mean(-1); f77,f85,red,blu=[8+1,10,11],[13,14,15],[17,18,19],[6,7]; f77=[9,10,11]
        for lab,A,B_ in(('7.7 (7.25-8.0) minus 9.25-10',f77,red),('8.5 (8.25-9.0) minus 9.25-10',f85,red),('7.7 minus 6.5-7.0',f77,blu),('8.5 minus 6.5-7.0',f85,blu),('8.5 minus 7.7',f85,f77),('9.25-10 minus 5-7',red,list(range(8)))):
            c0=S(d,A)-S(d,B_); ce=np.hypot(np.sqrt((s[A]**2).sum())/len(A),np.sqrt((s[B_]**2).sum())/len(B_)); dc=S(a,A)-S(a,B_); de=np.sqrt(((S(D,A)-S(D,B_))**2).sum()); print('  contrast %-30s published %+5.0f +- %3.0f, changes by %+4.0f +- %3.0f = %+.2f of its error'%(lab,c0,ce,dc,de,dc/ce))
        x=np.arange(20); Wt=1/s[:20]**2; ch0=(a[:20]**2*Wt).sum(); mu=(a[:20]*Wt).sum()/Wt.sum(); print('  size of the change against the published errors, 5-10 um: %.1f sigma, %.1f after one free offset (%+.0f ppm)'%(ch0**.5,(((a[:20]-mu)**2*Wt).sum())**.5,mu))
    with open(R/'sizes.csv','w') as f: q=csv.writer(f); q.writerow('reduction um published_ppm published_err refit_ppm add_own_ppm add_theirs_ppm add_err obs2_ppm'.split()); q.writerows([[t[0]]+['%.4g'%v if j==0 else '%.1f'%v for j,v in enumerate(t[1:])] for t in tab])
