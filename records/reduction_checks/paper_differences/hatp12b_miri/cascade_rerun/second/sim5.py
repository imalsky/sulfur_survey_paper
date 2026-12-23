from gp5 import *
import gp5
# model options: 'ours' linear+ramp, LD fixed; 'dyrek' quadratic+ramp, LD free (linearised)
def design(q,v,ld,mode,extra=None):
    tt=q['tt'];x=tt-tt.mean();tau=tt-tt[0];T=q['T'];D=q['D'];add=[]
    if mode!='ours': add.append(T*(x*4)**2)
    if mode=='dyrek':
        for j in (0,1): l=np.array(ld,float);l[j]+=.02;add.append((q['Tld'][j]-T)/.02)
    B=[]
    for r in (R1 if v.ramp else [None]): B.append(np.stack([D,T,T*x]+([T*np.exp(-r*tau)] if v.ramp else [])+add+([] if extra is None else [extra]),1))
    return np.array(B)
def red(q,A):
    """two OU terms (0.1 h and 1 h) + white, restricted likelihood"""
    tt=q['tt'];y=q['y'];s=q['s']*1e-6;n=len(y);dT=abs(tt[:,None]-tt[None])*24;K=[np.exp(-dT/.1),np.exp(-dT/1.)]
    def C(p): return s**2*(np.exp(2*p[0])*K[0]+np.exp(2*p[1])*K[1]+np.exp(2*p[2])*np.eye(n))
    def nl(p):
        L=cho_factor(C(p),lower=True);W=cho_solve(L,A);M=A.T@W;b=np.linalg.solve(M,W.T@y);r=y-A@b;return .5*(r@cho_solve(L,r))+np.log(np.diag(L[0])).sum()+.5*np.linalg.slogdet(M)[1]
    z=min((minimize(nl,p,method='L-BFGS-B',bounds=[(-4,3),(-4,3),(-.3,.5)]) for p in ((-1,-1,0),(-3,-1,0),(-1,-3,0))),key=lambda z:z.fun)
    return np.exp(z.x),C(z.x),z.fun
def job2(a):
    t,i,dts,rows,spot=a;v=load(t);ld=v.ld[i]
    for a_,b_ in spot: v.use&=np.logical_not((v.tm>=a_)&(v.tm<=b_))
    cols=v.rows[i] if rows=='all' else v.rows[i][np.logical_not(v.m4.all(0)[v.rows[i]])]
    tt,y,s,T,D,F=prep(v,bincurve(v,cols),ld,dts);q=dict(t=t,i=i,w=.5*(v.lo[i]+v.hi[i]),tt=tt,y=y,s=s*1e6,T=T,D=D)
    q['Tld']=[]
    u=v.tm[v.use]
    for j in (0,1): l=np.array(ld,float);l[j]+=.02;q['Tld'].append(np.interp(tt,u,shape(v,u,l)[0]))
    rng=np.random.default_rng(i);out=dict(t=t,i=i,w=q['w'],s=s*1e6);modes=('ours','quad','dyrek') if v.ramp else ('ours',)
    B0=design(q,v,ld,'ours');_,_,b=solve(B0,y[None],s,v.ramp,(0,));A=B0[b[0]];p,C,_=red(q,A);out['p']=p
    L=np.linalg.cholesky(C);W=rng.standard_normal((400,len(tt)));base=T*(1+.0)     # add to a clean light curve with the visit's own ramp
    c=np.linalg.lstsq(A,y,rcond=None)[0];clean=A@c
    for m in modes:
        B=design(q,v,ld,m);(o,),_,_=solve(B,y[None],s,v.ramp,(0,));out[m]=((v.o['rp']**2+o[0][0])*1e6,o[1][0]*1e6)
        for nm,Y in (('white',clean+s*W),('red',clean+W@L.T)):
            (o,),_,_=solve(B,Y,s,v.ramp,(0,));out[m+'_'+nm]=(np.std(o[0])*1e6,np.sqrt(np.mean(o[1]**2))*1e6)
    fk=[]
    for f in F:
        r=[]
        for m in modes:
            Bf=design(q,v,ld,m,f);k=Bf.shape[2]-1;(o,),_,_=solve(Bf,y[None],s,v.ramp,(k,));r+= [o[0][0]*1e6,o[1][0]*1e6]
            if m=='ours':
                for Y in (clean+s*W[:200],clean+(W@L.T)[:200]): (o,),_,_=solve(Bf,Y,s,v.ramp,(k,));r.append(np.std(o[0])*1e6)
        fk.append(r)
    out['fk']=np.array(fk);out['modes']=modes;return out
