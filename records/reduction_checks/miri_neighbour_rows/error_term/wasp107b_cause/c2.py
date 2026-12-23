"""What is left after exchange: wide bands with sharp and soft edges, ramp marginalised; and the wavelength trend of the fake dips"""
from a7 import *
def zdeg(d,e,deg,x):
    X=np.stack([x**k for k in range(deg+1)],1); o=np.empty_like(d)
    for i in range(len(d)): q=np.linalg.qr(X/e[i][:,None])[0]; z=d[i]/e[i]; o[i]=z-q@(q.T@z)
    return o
if __name__=='__main__':
    for v in VIS:
        f,F,W,D,w,X,fl,o1=prep(v,30); o=load(v); z=np.load('rows_'+v+'.npz'); Y=z['Y']; n=len(w)
        if o.nb>1: m=len(Y)//o.nb*o.nb; Y=Y[:m].reshape(m//o.nb,o.nb,-1).mean(1)
        for nm,K,pr in (('white',WH,None),('mat',mat(),pubprior)):
            d,e=run(o,o.Y,K,prior=pr); x=lam-7.5; s=[np.sqrt((zdeg(d[1:],e[1:],g,x)**2).sum(1)/(19-g)) for g in (0,1,2)]
            sl=[np.polyfit(x,d[i],1,w=1/e[i],cov='unscaled') for i in range(1,len(d))]
            print('%-10s %-5s about mean %.2f | about line %.2f | about parabola %.2f || slope ppm/um by position'%(v,nm,*[np.median(q) for q in s]),np.array([q[0][0] for q in sl]).round(0),'z',np.array([q[0][0]/q[1][0,0]**.5 for q in sl]).round(1))
        for wd in (.5,1.,1.25):
            c=np.arange(5+wd/2,10,wd); a=np.where(abs(w[None]-c[:,None])<=wd/2,fl,0); b=np.where(abs(w[None]-c[:,None])<=wd,fl*np.cos(np.pi*(w[None]-c[:,None])/2/wd)**2,0); 
            for nm,M in (('sharp',a),('soft ',b)):
                M=M/M.sum(1,keepdims=True); r=[]
                for K,pr in ((WH,None),(mat(),pubprior)):
                    d,e=run(o,Y@M.T,K,prior=pr); r.append((np.median(sc(d[1:],e[1:])),d,e))
                print('   %.2f um %s edges: white %.2f GP %.2f'%(wd,nm,r[0][0],r[1][0]),'' if wd<1.25 else '\n'+str(np.concatenate([o.k[:,None],r[0][1][1:],],1).round(1))+' +-'+str(np.median(r[0][2][1:],0).round(0)))
