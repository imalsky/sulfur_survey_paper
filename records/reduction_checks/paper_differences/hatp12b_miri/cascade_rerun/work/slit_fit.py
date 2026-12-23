"""Slit visit: depth spectrum in 0.2 um bins (the published CASCADe grid) by least squares with several start-of-visit models; own slope 5.2-10 um and depth at 7.5 um."""
import sys;sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work')
import numpy as np,batman,score as S,fast as f
from scipy.ndimage import median_filter
from scipy.optimize import minimize_scalar
W=S.W+'/work'
def clean(F,k=11,s=4.5):
    F=np.where(np.isfinite(F),F,np.nan); m=median_filter(np.nan_to_num(F,nan=0.),size=(k,1),mode='nearest'); r=F-m; sg=1.4826*np.nanmedian(abs(r),0); b=np.logical_not(abs(r)<s*sg); G=np.where(b,m,F); return G,b
def tm(t,u,t0,dt,rp=.1357,a=0.037*215.032/.679,inc=88.9):
    p=batman.TransitParams();p.t0=t0;p.per=3.21305762;p.rp=rp;p.a=a;p.inc=inc;p.ecc=0;p.w=90;p.limb_dark='quadratic';p.u=list(u)
    return batman.TransitModel(p,t,supersample_factor=5,exp_time=dt/86400).light_curve(p)
z=np.load(S.W+'/work/res/F1_0009.npz'); LDW=np.sort(z['wave1'].ravel()) if 'ldw' not in z else z['ldw']
def ldc(w): return (np.interp(w,[5.1,9.9],[.0878,.0590]),np.interp(w,[5.1,9.9],[.1109,.0743]))   # ExoTETHyS Stagger values at both ends
def fit(y,t,w,t0,dt,cut,model,extra=(),rp=.1357):
    if np.logical_not(np.median(y)>0): return np.nan,np.nan,np.nan
    u=ldc(w); tr=(tm(t,u,t0,dt,rp)-1)/rp**2; t=t[cut:]; y=y[cut:]; tr=tr[cut:]; x=(t-t[0]); X=x/x[-1]; ex=[(e[cut:]-e[cut:].mean())/e[cut:].std() for e in extra]
    def ols(cols,g):
        A=np.column_stack([np.ones(len(X)),*cols,*ex,tr]); c,*_=np.linalg.lstsq(A[g],y[g],rcond=None); return A,c,y-A@c
    def cols(tau=None):
        c=[X] if 'lin' in model or 'ramp' in model else []
        if 'quad' in model: c=[X,X**2]
        if 'cub' in model: c=[X,X**2,X**3]
        if tau is not None: c.append(np.exp(-x/tau))
        return c
    g=np.ones(len(y),bool)
    for it in range(4):
        tau=None
        if 'ramp' in model:
            h=lambda lt:np.sum(ols(cols(np.exp(lt)),g)[2][g]**2); grid=np.log(np.geomspace(.004,.3,14)); v=[h(q) for q in grid]; i=int(np.argmin(v)); tau=np.exp(minimize_scalar(h,bounds=(grid[max(i-1,0)],grid[min(i+1,13)]),method='bounded').x)
        A,c,r=ols(cols(tau),g); s=1.4826*np.median(abs(r[g])); g=abs(r)<4*s
    C=np.linalg.inv(A[g].T@A[g])*np.var(r[g]); return c[-1]/c[0]*1e6,np.sqrt(C[-1,-1])/c[0]*1e6,np.std(r[g])/c[0]*1e6
def spec(Y,t,dt,t0,cut,model,ws,extra=(),y_is=None):
    return np.array([fit(y,t,w,t0,dt,cut,model,extra) for y,w in zip(Y,ws)])
def own(o,ws,lo=5.2,hi=10):
    g=(ws>lo)&(ws<hi); c,sd,r=S.fit(ws[g],o[g,0],o[g,1],1); chi=np.sum((r/o[g,1])**2)/(g.sum()-2); return c[0],sd[0]*max(1,np.sqrt(chi)),c[1],sd[1]*max(1,np.sqrt(chi)),chi
if __name__=='__main__':
    d=np.load(W+'/slit_rows.npz'); F,b=clean(d['flux']); w=d['wave']; t=d['t']; dt=27.75
    bad=np.flatnonzero(((d['dq'][0]&1)>0)|(b.mean(0)>.1)|(np.isfinite(d['flux']).mean(0)<.9)); print('rows flagged',w[bad].round(2))
    o=np.argsort(-w); w=w[o]; F=F[:,o]; keep=np.logical_not(np.isin(o,bad))
    ws=S.pw; Y=[]
    for x in ws: k=f.weights(w,x-.1,x+.1)*keep; Y.append(F@k)
    Y=np.array(Y); n0=205
    for n in(204,205,206):
        t0=60102.5957120+n*3.21305762
        if t[0]<t0<t[-1]: n0=n; T0=t0
    wl=Y[(ws>5)&(ws<10)].sum(0); r=[(fit(wl,t,7.,T0+q,dt,300,'quad'),q) for q in np.arange(-.004,.0041,.0004)]
    q=min(r,key=lambda v:v[0][2]); print('t0 predicted',T0,'best shift (s)',q[1]*86400,'white depth',q[0]); T0+=q[1]
    np.savez(W+'/slit_bins.npz',Y=Y,t=t,ws=ws,T0=T0)
    for cut in(50,100,200,300,400):
        for m in('lin','quad','ramp','cub'):
            s=spec(Y,t,dt,T0,cut,m,ws); a=own(s,ws); k=(ws>5.2)&(ws<10); print('%4d %-5s own slope %6.0f +- %3.0f  depth(7.5) %6.0f +- %3.0f chi2/dof %.2f'%(cut,m,*a),'| - CASCADe slope %5.0f'%S.score(s[:,0])['slope'],'| 9-10um',s[(ws>9)&(ws<10),0].mean().round(0))
