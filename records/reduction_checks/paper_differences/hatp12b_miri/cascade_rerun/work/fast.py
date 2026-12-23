"""Fast linear stand-in for the regression: per-bin OLS on time order k, position, FWHM and the transit shape; fractional rows as CASCADe."""
import sys;sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work')
import numpy as np,batman,score as S
W=S.W+'/work'
def tm(t,u):
    p=batman.TransitParams();p.t0=60102.5957120;p.per=3.21305762;p.rp=.1357;p.a=0.037*215.032/.679;p.inc=88.9;p.ecc=0;p.w=90;p.limb_dark='quadratic';p.u=list(u)
    return batman.TransitModel(p,t,supersample_factor=5,exp_time=24.15/86400).light_curve(p)
def edges(w):   # row edges in wavelength (w decreasing with row)
    e=np.empty(len(w)+1); e[1:-1]=.5*(w[1:]+w[:-1]); e[0]=w[0]+(w[0]-w[1])/2; e[-1]=w[-1]-(w[-2]-w[-1])/2; return e
def weights(w,lo,hi):
    e=edges(w); a,b=e[1:],e[:-1]; return np.clip(np.minimum(b,hi)-np.maximum(a,lo),0,None)/(b-a)
def bins(d,w,ed,scale=True):
    ok=np.isfinite(w)&(w>3.95); r=np.flatnonzero(ok); F=d['flux'][:,r]; 
    out=[]
    for lo,hi in ed: k=weights(w[r],lo,hi); out.append(F@k)
    return np.array(out)
def depth(Y,d,cut,order=2,reg=('pos','fwhm'),u=(0.08,0.11),k2=None):
    t=d['t']; m0=tm(t,u); t=t[cut:]; x=(t-t.mean())/np.ptp(t); z=lambda v:(v-v.mean())/v.std()
    tr=(m0[cut:]-1)/(.1357**2)
    out=[]
    for y in Y:
        y=y[cut:]
        if np.logical_not(np.median(y)>0): out.append((np.nan,np.nan)); continue
        g=np.ones(len(y),bool)
        for _ in range(4):
            A=np.column_stack([np.ones(len(x))]+[x**j for j in range(1,order+1)]+[z(d[q][cut:]) for q in reg]+[tr]); c,*_=np.linalg.lstsq(A[g],y[g],rcond=None); r=y-A@c; s=1.4826*np.median(abs(r[g])); g=abs(r)<4*s
        # baseline taken out of transit at mid transit
        C=np.linalg.inv(A[g].T@A[g])*np.var(r[g]); out.append((c[-1]/c[0],np.sqrt(C[-1,-1])/c[0]))
    return np.array(out).T*1e6
if __name__=='__main__':
    ed=np.column_stack([S.pw-.1,S.pw+.1])
    sel=S.sel
    for rows in('rows_h3','rows_A'):
        d=dict(np.load(f'{W}/{rows}.npz')); i=np.arange(416.)
        for cut in(6,75,194):
            for wm in('wave0009','wave0006'):
                w=d[wm]; ok=np.isfinite(w); o=[]
                for s in np.arange(-3,3.01,.5):
                    ws=np.interp(i+s,i[ok],w[ok],left=np.nan,right=np.nan); q,e=depth(bins(d,ws,ed),d,cut); k=S.score(q); o.append(k['chi1'])
                    if s==0: s0=k
                print(rows,cut,wm,'chi1 at shift -3..3 rows',np.round(o,1),'| s=0 rms %.0f rmsl %.0f med %.0f slope %.1f q5.1 %.0f q5.3 %.0f'%(s0['rms'],s0['rmsl'],s0['med'],s0['slope'],s0['q'][0],s0['q'][1]))
