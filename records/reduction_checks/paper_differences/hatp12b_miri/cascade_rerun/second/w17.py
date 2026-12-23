from barB import *
RW='/scratch/imalsky/h12_cascade/rows/';v=load('HAT-P-12b');RP=np.sqrt(.0183)
def one(n,h1,a,b,cut,lo,hi,prof,f0=.58,fd=.38):
    z=np.load(RW+'blank_%s.npz'%n);t=z['t'].astype(np.float64);t=t-2400000.5 if t[0]>2e6 else t;g=(t-t[0])*24<=h1;t=t[g];wv=z['wave0009'];L=t[-1]-t[0]
    p=batman.TransitParams();p.t0=t[0]+f0*L;p.per=v.per*fd*L/(2.34/24);p.a=v.o['a_rs'];p.inc=v.o['inc'];p.ecc=0.;p.w=90.;p.u=list(map(float,v.ld[int(np.argmin(abs(.5*(v.lo+v.hi)-.5*(a+b))))]));p.limb_dark='quadratic';p.rp=RP;m=batman.TransitModel(p,t);T=m.light_curve(p);p.rp=RP+1e-4;D=(m.light_curve(p)-T)/((RP+1e-4)**2-RP**2)
    y=np.nansum(z['f'][g][:,(wv>=a)&(wv<b)],1)*T;t,y,T,D=t[cut:],y[cut:],T[cut:],D[cut:];k=clip(y);t,y,T,D=t[k],y[k]/np.median(y[k][-len(y)//4:]),T[k],D[k];x=(t-t.mean())*4;R=np.geomspace(lo,hi,80);q=[]
    for r in R: A=np.stack([D,T,T*x,T*np.exp(-r*(t-t[0]))],1);N=np.linalg.inv(A.T@A);c=N@(A.T@y);q.append((((y-A@c)**2).sum(),c[0],N[0,0],c[3]))
    q=np.array(q);s2=q[:,0].min()/(len(y)-5);w=np.exp(-.5*(q[:,0]-q[:,0].min())/s2)
    if prof: w=(np.arange(80)==q[:,0].argmin())*1.
    w/=w.sum();d=w@q[:,1];return d*1e6,np.sqrt(w@(q[:,2]*s2+(q[:,1]-d)**2))*1e6,R[q[:,0].argmin()]
B5=[(x,x+.2) for x in np.arange(9,9.99,.2)]
for n,h1 in (('WASP-17b',3.55),('WASP-17a',2.85),('HAT-P-26',2.45),('TOI-1442',99),('TOI-1075',99)):
    for cut in (0,6,20):
        for lo,hi in ((5,100),(3.3,250)):
            for prof in (0,1):
                o=np.array([one(n,h1,a,b,cut,lo,hi,prof) for a,b in B5]);w=o[:,1]**-2.;s=one(n,h1,9,10,cut,lo,hi,prof)
                print('%-8s cut %2d r %g-%g %s | five 0.2 um bins: mean %+5.0f+-%.0f, each %s, rates %s | one 9-10 bin %+5.0f+-%.0f rate %.0f'%(n,cut,lo,hi,'best fit    ' if prof else 'marginalised',w@o[:,0]/w.sum(),w.sum()**-.5,o[:,0].round(0).astype(int).tolist(),o[:,2].round(0).astype(int).tolist(),*s))
