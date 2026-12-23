from mapA import *
from p import stat
def bins(v,ed,fitf,use352=False,opt=None):
    out=[]
    for a,c in ed:
        cols=np.flatnonzero((v.w>=a)&(v.w<c)&((v.x!=352)|use352));y=bincurve(v,cols);ld=v.ld[int(np.argmin(abs(.5*(v.lo+v.hi)-.5*(a+c))))];out.append(fitf(v,y,ld))
    return np.array(out)
def f_ours(v,y,ld,quad=False,ramp=True,trim=0,r1=None):
    use=v.use.copy();use[:trim]=False;tt=v.tm[use];y=y[use];g=clip(y);y=y[g]/np.median(y[g][-200:]);T,D=shape(v,tt[g],ld);x=tt[g]-tt[g].mean();r=fit(tt[g],y,T,D,ramp,T*(x*4)**2 if quad else None);return r['d']*1e6+v.o['rp']**2*1e6,r['e']*1e6
def bar(w,o,dp,ep,lab):
    s,r=stat(w,o[:,0],o[:,1],dp,ep);A=np.stack([np.ones(len(w)),w-w.mean()],1);S=np.hypot(o[:,1],ep);res=o[:,0]-dp;b=np.linalg.lstsq(A/S[:,None],res/S,rcond=None)[0];sc=np.std(res-A@b)
    print('%-34s n %d off %+.0f | median %.3f | >2: %d %s | ratio %.2f | slope %+.0f (%.1f scaled, %.1f plain) | scatter about line %.0f | bad %s'%(lab,len(w),s['off'],np.median(abs(r)),(abs(r)>2).sum(),(np.mean(abs(r)>2)).round(3),np.median(o[:,1]/ep),s['slope'],abs(s['nsig']),abs(s['plain']),sc,[(round(float(w[i]),2),round(float(r[i]),2)) for i in np.flatnonzero(abs(r)>2)]));return s,r
if __name__=='__main__':
    v=load('HAT-P-12b');print('clip',v.clip)
    p=pd.read_csv(B+'HAT-P-12b/MIRI_LRS_Heinke.csv',index_col=0);p=p[(p.wave_low>=4.999)&(p.wave_hig<=10.001)];ed=np.c_[p.wave_low,p.wave_hig];w=p.wave.values;dp=p['rp/rs'].values**2*1e6;ep=2*p['rp/rs'].values*p['rp/rs_err_low'].values*1e6
    pp=pd.read_csv(B+'HAT-P-12b/MIRI_LRS_Heinke_pinned.csv',index_col=0);pp=pp[(pp.wave_low>=4.999)&(pp.wave_hig<=10.001)]
    ep6=2*pp['rp/rs'].values*pp['rp/rs_err_low'].values*1e6
    o6=bins(v,np.c_[pp.wave_low,pp.wave_hig],f_ours);bar(pp.wave.values,o6,pp['rp/rs'].values**2*1e6,ep6,'pinned 0006 edges, ours')
    X={}
    for lab,kw in (('0009, ours (ramp free, linear)',{}),('0009, +quadratic',dict(quad=True)),('0009, no ramp',dict(ramp=False)),('0009, no ramp, trim 200',dict(ramp=False,trim=200)),('0009, ramp, trim 50',dict(trim=50)),('0009, ramp, trim 100',dict(trim=100)),('0009, quad, no ramp, trim 100',dict(quad=True,ramp=False,trim=100))):
        X[lab]=bins(v,ed,lambda a,b,c:f_ours(a,b,c,**kw));bar(w,X[lab],dp,ep,lab)
    bar(w,bins(v,ed,f_ours,True),dp,ep,'0009, ours, 352 in')
    # TEATRO vs CASCADe on common wavelengths, and ours vs TEATRO
    q=pd.read_csv(B+'HAT-P-12b/MIRI_LRS_TEATRO.csv',index_col=0);q=q[(q.wave_low>=4.95)&(q.wave_hig<=10.05)];qd=q['rp/rs'].values**2*1e6;qe=2*q['rp/rs'].values*q['rp/rs_err_low'].values*1e6;bar(q.wave.values,bins(v,np.c_[q.wave_low,q.wave_hig],f_ours),qd,qe,'TEATRO, ours')
    pickle.dump((w,ed,dp,ep,X),open('/scratch/imalsky/h12_check/barB.pkl','wb'))
    o=X['0009, ours (ramp free, linear)'];print(pd.DataFrame(dict(w=w,ours=o[:,0],e=o[:,1],pub=dp,ep=ep,diff=o[:,0]-dp,nr=[((v.w>=a)&(v.w<c)).sum() for a,c in ed])).round(0).to_string())
