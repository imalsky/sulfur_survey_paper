from gp5 import *
# HD 209458b: fake PARTIAL transits like the real one: cut the data end by delta and put the same ingress at the same distance from the new end
def f(a):
    i,dl=a;v=load('HD209458b');t0=v.o['t0_bmjd'];v.use&=v.tm<=v.tm[-1]-dl/24.;ld=v.ld[i];cols=v.rows[i][np.logical_not(v.m4.all(0)[v.rows[i]])]
    tt,y,s,T,D,F=prep(v,bincurve(v,cols),ld,[-dl] if dl else [])
    if dl: D=F[0]
    if dl and T.min()<1-1e-9: B=basis(tt,T,D,False,None);T0,D0=T,None
    B=basis(tt,T if dl==0 else np.ones(len(tt)),D,False);(o,),_,_=solve(B,y[None],s,False,(2,));return o[0][0]*1e6,o[1][0]*1e6
if __name__=='__main__':
    P=Pool(6)
    for dl in (0,.9,1.0,1.2,1.4,1.6,1.8):
        r=np.array(P.map(f,[(i,dl) for i in range(20)]));z=r[:,0]/r[:,1];c=np.average(r[:,0],weights=r[:,1]**-2.);zc=(r[:,0]-c)/r[:,1];h=lambda x:x[1:-1]-.5*(x[:-2]+x[2:]);hz=h(r[:,0])/np.sqrt(r[1:-1,1]**2+.25*(r[:-2,1]**2+r[2:,1]**2))
        print('cut %.1f h: z rms %.2f common removed %.2f (common %+.0f) err %.0f | second-difference z rms %.2f'%(dl,np.sqrt(np.mean(z**2)),np.sqrt(np.sum(zc**2)/19),c,np.median(r[:,1]),np.sqrt(np.mean(hz**2))),'(real transit)' if dl==0 else '')
