# TOI-1130b order 2, 0.642-0.831 um: which fit ingredient moves our depth, on our own Stage 3 light curves
import sys;sys.dont_write_bytecode=True;sys.path.insert(0,'.')
from t1130_lib import *
STEP=217;LO,HI=0.642035,0.831205
D={o:spec(o) for o in (1,2)};n=np.arange(len(D[1][0]));orb=json.load(open(A+'/orbit.json'))['detectors']
lc=h5py.File(glob.glob(A+'/order2/Stage4_sci/*/*/*LCData.h5')[0]);L=lc['exotic-ld_quad'][:];wl,wh=lc['wave_low'][:],lc['wave_hi'][:];wm=.5*(wl+wh)
def ldat(w): return np.array([np.interp(w,wm,L[:,0]),np.interp(w,wm,L[:,1])]).T
def tm(t,rp,t0,a,inc,u,e=0.,om=90.):
    p=batman.TransitParams();p.t0=t0;p.per=PER;p.a=a;p.inc=inc;p.ecc=e;p.w=om;p.u=[float(u[0]),float(u[1])];p.limb_dark='quadratic';p.rp=rp;return batman.TransitModel(p,t).light_curve(p)
def clip(y,k=5):
    r=y-pd.Series(y).rolling(21,center=True,min_periods=1).median().values;return abs(r)<k*1.4826*np.median(abs(r))
def white(o,k,use,inc=None,ecc=(0.,90.),u=None,step=False,quad=False,a0=None,t0=None,full=False):
    """free: rp,t0,a (unless given),inc if inc None,LD if u None; linear terms profiled"""
    t,x,w,f=D[o];y=summ(f,k);use=use&clip(y);T=t[use];Y=y[use];tc=T-T.mean();st=(n[use]>=STEP)*1.
    nm=['rp','t0']+(['a'] if a0 is None else [])+(['inc'] if inc is None else [])+(['u1','u2'] if u is None else [])
    x0=dict(rp=.0483,t0=60546.6522,a=14.,inc=87.8,u1=.35,u2=.2);sc=dict(rp=1e-3,t0=1e-4,a=.3,inc=.2,u1=.1,u2=.1)
    def parts(v,T_=T,tc_=None,st_=None):
        q=dict(zip(nm,v));tc_=tc if tc_ is None else tc_;st_=st if st_ is None else st_
        m=tm(T_,q['rp'],q.get('t0',t0),q.get('a',a0),q.get('inc',inc),(q['u1'],q['u2']) if u is None else u,*ecc);return m,np.stack([m,m*tc_]+([m*st_] if step else [])+([m*tc_**2] if quad else []),1)
    def res(v): m,B=parts(v);c=np.linalg.lstsq(B,Y,rcond=None)[0];return (Y-B@c)*1e5
    lo=dict(rp=.03,t0=60546.64,a=9,inc=85.5,u1=0,u2=-.3);hi=dict(rp=.07,t0=60546.665,a=18,inc=90,u1=1,u2=1)
    s=least_squares(res,[x0[q] for q in nm],x_scale=[sc[q] for q in nm],bounds=([lo[q] for q in nm],[hi[q] for q in nm]));C=np.linalg.pinv(s.jac.T@s.jac)*(s.fun**2).sum()/(len(Y)-len(nm)-2)
    q=dict(zip(nm,s.x));q['depth']=q['rp']**2*1e6;q['e']=2*q['rp']*C[0,0]**.5*1e6;q['rms']=s.fun.std()*10;q['a']=q.get('a',a0)
    if full:
        c=np.linalg.lstsq(parts(s.x)[1],Y,rcond=None)[0];M=parts(s.x,t,t-T.mean(),(n>=STEP)*1.)[0];q['cm']=y/M/np.median((y/M)[use]);q['c']=c
    return q
def lin(o,ks,use,O,u,ecc=(0.,90.),step=False,cm=None,quad=False,extra=None):
    """linearised depth for each group of columns; orbit O=(t0,a,inc); u per group"""
    t,x,w,f=D[o];out=[]
    for k,u_ in zip(ks,u):
        y=summ(f,k)/(1 if cm is None else cm);us=use&clip(y);T=t[us];tc=T-T.mean();r0=.0483;m=tm(T,r0,*O,u_,*ecc);d=(tm(T,r0+1e-4,*O,u_,*ecc)-m)/((r0+1e-4)**2-r0**2);B=[m,m*tc,d]+([m*(n[us]>=STEP)] if step else [])+([m*tc**2] if quad else [])+([m*(z[us]-z[us].mean()) for z in extra] if extra is not None else []);B=np.stack(B,1);c=np.linalg.lstsq(B,y[us],rcond=None)[0];r=y[us]-B@c;C=np.linalg.inv(B.T@B)*r.var();out.append((( c[2]/c[0]+r0**2)*1e6,C[2,2]**.5/c[0]*1e6))
    return np.array(out)
def wmean(r): a=np.average(r[:,0],weights=r[:,1]**-2.);return a,(r[:,1]**-2.).sum()**-.5
