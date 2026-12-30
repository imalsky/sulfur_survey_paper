from gp5 import *
from astropy.io import fits
M6=fits.getdata('/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/specwcs_0006_map.fits',1).astype(float)
B='/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/pass_bar_references/'
REF={'HAT-P-12b':'MIRI_LRS_Heinke','HAT-P-12b TEATRO':'MIRI_LRS_TEATRO','WASP-39b':'MIRI_LRS_Eureka','WASP-80b':'MIRI_LRS_Triantafillides','WASP-107b':'MIRI_LRS_Dyrek','HD209458b':'MIRI_LRS_Chubb'}
FR=np.round(np.arange(-1.5,3.01,.25),2)
def row_edges(v,e,f):
    """fractional row of a wavelength on the map 0006+(0009-0006)*f, interpolated in rows"""
    o=np.argsort(v.x);x=v.x[o].astype(float);w9=v.w[o];w6=M6[v.x[o],36];w=w6+f*(w9-w6);return np.interp(e,w[::-1],x[::-1])
def depths(a):
    key,mode,use352=a;t=key.split()[0];v=load(t);p=pd.read_csv(B+t+'/'+REF[key]+'.csv',index_col=0)
    sp={'WASP-80b':[(59846.202213,59846.207459),(59846.227504,59846.255334)]}.get(t,[])
    for a_,b_ in sp: v.use&=np.logical_not((v.tm>=a_)&(v.tm<=b_))
    p=p[(p.wave_low>=4.95)&(p.wave_hig<=10.35)].reset_index(drop=True);out=np.full((len(FR),len(p),2),np.nan);C={}
    tt=v.tm[v.use]
    for i,f in enumerate(FR):
        lo,hi=row_edges(v,p.wave_low.values,f),row_edges(v,p.wave_hig.values,f)
        for j in range(len(p)):
            R=v.x[(v.x<=lo[j]+1e-6)&(v.x>hi[j]+1e-6)];R=[int(r) for r in R if use352 or r!=352];k=tuple(sorted(R))
            if not k: continue
            if k not in C:
                cols=[int(np.flatnonzero(v.x==r)[0]) for r in k];y=bincurve(v,cols)[v.use];g=clip(y);y=y[g]/np.median(y[g][-(g.sum()//4):]);ld=v.ld[int(np.argmin(abs(.5*(v.lo+v.hi)-v.w[cols].mean())))]
                T,D=shape(v,tt[g],ld);ex=None
                if mode=='quad': x=tt[g]-tt[g].mean();ex=T*(x*4)**2
                r=fit(tt[g],y,T,D,v.ramp,ex);C[k]=(r['d']*1e6+v.o['rp']**2*1e6,r['e']*1e6)
            out[i,j]=C[k]
    d=p['rp/rs'].values**2*1e6;e=p['rp/rs'].values*(p['rp/rs_err_low']+p['rp/rs_err_hih']).values*1e6
    return key,mode,use352,p.wave.values,d,e,out
if __name__=='__main__':
    J=[(k,m,u) for k in REF for m in ('ours','quad') for u in (True,False)]
    with Pool(12) as P: X=P.map(depths,J,chunksize=1)
    pickle.dump(X,open('/scratch/imalsky/h12_check/mapA.pkl','wb'))
    rng=np.random.default_rng(0)
    for key,mode,u,w,d,e,o in X:
        ok=np.isfinite(o[:,:,0]).all(0)&(w<10.0+.15);x=w[ok];n=ok.sum();A=np.stack([np.ones(n),x-x.mean()],1);S=np.hypot(o[:,ok,1].mean(0),e[ok])
        def rs(dd,pp): r=(dd-pp)/S;Aw=A/S[:,None];return r-Aw@np.linalg.lstsq(Aw,r,rcond=None)[0]
        c=np.array([np.sum(rs(o[i,ok,0],d[ok])**2) for i in range(len(FR))]);b=int(np.argmin(c));i0,i1=list(FR).index(0),list(FR).index(1);s2=min(c[i0],c[i1])/(n-2)
        rr=[rs(o[i,ok,0],d[ok]) for i in (i0,i1)];D=rr[0]**2-rr[1]**2;bt=np.array([D[rng.integers(0,n,n)].sum() for _ in range(4000)])
        # simulate truth 0006 / 0009 with residual scatter to get the discriminating power
        ds=o[i0,ok,0]-o[i1,ok,0];pw=np.sum((ds/S-A/S[:,None]@np.linalg.lstsq(A/S[:,None],ds/S,rcond=None)[0])**2)/s2
        print('%-17s %-5s 352 %-5s n %d chi2: 0006 %.1f  0009 %.1f  best f %.2f (%.1f) | scaled dchi2(0006-0009) %+.1f, expected +-%.1f | bootstrap P(0009 better) %.3f | rms ppm 0006 %.0f 0009 %.0f'%(key,mode,u,n,c[i0],c[i1],FR[b],c[b],(c[i0]-c[i1])/s2,pw,np.mean(bt>0),np.std(rr[0]*S),np.std(rr[1]*S)))
        if mode=='ours' and u: print('      f',dict(zip(FR.tolist(),c.round(1).tolist())))
