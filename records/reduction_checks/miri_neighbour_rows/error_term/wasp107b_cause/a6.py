from rows import *
ed=np.array([.3,1,2,4,8,16,40]); 
def cs(o,Y,W,sl):
    h=o.h; A=np.stack([o.q0,np.ones(o.n),h-h.mean()]+([np.exp(-r/24*h) for r in (20,60)] if o.ramp else []),1); q=np.linalg.qr(A)[0]; R=(Y-q@(q.T@Y))*1e6
    dt=np.median(np.diff(h)); F=np.fft.rfft(R,axis=0)*np.sqrt(2*dt/o.n); f=np.fft.rfftfreq(o.n,dt); return f,F
for v in VIS:
    z=np.load('rows_'+v+'.npz'); o=load(v,1); f,F=cs(o,z['Y'],z['W'],None); hi=(f>.4*f[-1])
    for nm,g in (('<6',z['W']<6),('6-7.5',(z['W']>=6)&(z['W']<7.5)),('7.5-10',z['W']>=7.5)):
        G=F[:,g]; print(v,nm)
        cw=np.array([np.mean((G[hi][:,j:]*G[hi][:,:G.shape[1]-j].conj()).real) for j in range(8)])
        print('   white cov lag0..5 / lag0',(cw/cw[0])[:6],'sqrt %.0f'%np.sqrt(cw[0]))
        for a,b in zip(ed[:-1],ed[1:]):
            m=(f>a)&(f<=b); H=G[m]
            c=np.array([np.mean((H[:,j:]*H[:,:H.shape[1]-j].conj()).real) for j in range(8)])-cw; fc=np.exp(np.log(f[m]).mean())
            print('   f %4.1f-%4.1f/h excess P*f^1: %7.0f  -> A %.0f ppm | cov lag1..7 / lag0'%(a,b,c[0]*fc,np.sqrt(max(c[0]*fc,0))),c[1:]/c[0],'sum 1+2S %.2f'%(1+2*(c[1:4]/c[0]).sum()))
