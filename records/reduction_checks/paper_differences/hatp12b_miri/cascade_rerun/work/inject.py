"""Known transit put into transit-free slitless light curves. inject.py -> rows_I_<name>.npz + inject.json. Truth: rp^2 = 18300 ppm at every wavelength, limb darkening of the CASCADe run, HAT-P-12b geometry with the
period scaled so that the transit lasts 0.38 of the stretch; mid-transit at 0.58 of the stretch (the 1281 visit: ingress at 0.39, egress at 0.77)."""
import numpy as np,json,batman,sys,slit_fit as sf
W=sf.W; z=np.load(W+'/res/F1_0009.npz'); LW,LD=z['ldw'],z['ld']; o=np.argsort(LW); LW,LD=LW[o],LD[o]; RP=np.sqrt(.0183); T14=2.34/24
use={'TOI-1442':(0,99),'TOI-1075':(0,99),'TOI-561':(0,99),'GJ1132':(0,99),'TOI-1416':(0,99),'TOI-500':(0,99),'WASP-17a':(0,2.85),'WASP-17b':(0,3.55),'HAT-P-26':(0,2.45)}
use.update(json.loads(sys.argv[1]) if len(sys.argv)>1 else {})
out={}
for n,(h0,h1) in use.items():
    try: d=dict(np.load(f'{W}/blank_{n}.npz'))
    except FileNotFoundError: print('missing',n); continue
    t=d['t']; g=(t-t[0]>=h0/24)&(t-t[0]<=h1/24); t=t[g]-2400000.5 if t[0]>2e6 else t[g]; F=d['f'][g]; L=t[-1]-t[0]; per=3.21305762*(.38*L/T14); t0=t[0]+.58*L; dt=float(d['dt'])
    w=d['wave0009']; G=F.copy(); 
    for r in np.flatnonzero(np.isfinite(w)&(w>4)&(w<13)):
        p=batman.TransitParams();p.t0=t0;p.per=per;p.rp=RP;p.a=0.037*215.032/.679;p.inc=88.9;p.ecc=0;p.w=90;p.limb_dark='quadratic';p.u=[np.interp(w[r],LW,LD[:,0]),np.interp(w[r],LW,LD[:,1])]
        G[:,r]*=batman.TransitModel(p,t,supersample_factor=5,exp_time=dt/86400).light_curve(p)
    G2,_=sf.clean(G); sg=1.4826*np.median(abs(np.diff(G2,axis=0)),0)/1.414; sg[sg<=0]=1
    np.savez(f'{W}/rows_I_{n}.npz',flux=G2,err=np.broadcast_to(sg,G2.shape).copy(),dq=np.zeros(G2.shape,int),t=t,pos=d['pos'][g],fwhm=d['wid'][g]*2.355,wave0009=np.where((np.arange(416)>=110)&(np.arange(416)<395),w,np.nan),wave0006=w)
    out[n]=dict(t0=t0+2400000.5,per=per,dt=dt,n=len(t),hours=L*24); print(n,out[n],'mid flux drop',round(1-np.median(G2[abs(t-t0)<.1*L,250])/np.median(G2[-20:,250]),4))
json.dump(out,open(W+'/inject.json','w'))
