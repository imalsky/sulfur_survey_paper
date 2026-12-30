# effect of the common label correction on the R=100 order 1 bins of the installed spectra; and the Ahsoka labels
from red2 import *
import pandas as pd,batman
Z,Y,E,com,cw=pickle.load(open('/scratch/imalsky/tmp_redend/red4.pkl','rb'))
xc=np.interp(cw,MAP[::-1],X[::-1].astype(float));u=(xc-1024)/1024;q=np.polyfit(u,com,6);cor=np.polyval(q,(X-1024)/1024);cor[MAP>2.62]=cor[np.argmin(abs(MAP-2.62))];cor[MAP<.86]=cor[np.argmin(abs(MAP-.86))]
print('degree 6 through the common points, rms %.3f nm'%np.std(com-np.polyval(q,u)));np.save('/scratch/imalsky/tmp_redend/cor6.npy',cor);print({w:round(float(np.interp(w,MAP[::-1],cor[::-1])),2) for w in (.87,.95,1.1,1.3,1.4,1.5,1.6,1.75,2.0,2.1,2.18,2.25,2.35,2.45,2.6)},'coef (high to low)',q.round(3))
A=R+'data/inhouse_reductions/';PER={'WASP-39b':4.0552941,'WASP-96b':3.4252602,'WASP-107b':5.7214875,'WASP-166b':5.44354,'TOI-1130b':4.074554}
def g1(n,s): f=sorted(glob.glob(A+n+'_SOSS/order1/'+s));return h5py.File(f[-1])
for n in PER:
    b=g1(n,'Stage3/*/*/*SpecData.h5');x=b['x'][:].astype(int);w=b['wave_1d'][:].astype(float);f=b['optspec'][:];f=f.reshape(f.shape[0],-1);m=(b['optmask'][:]!=0).reshape(f.shape);t=b['time'][:].astype(np.float64);s4=g1(n,'Stage4_sci/*/*/*SpecData.h5');mk=(s4['optmask'][:]!=0).reshape(s4['time'].shape[0],-1).all(0);bad=set(s4['x'][:][mk].astype(int));o=json.load(open(A+n+'_SOSS/orbit.json'))['detectors']['order1'];c=pd.read_csv(A+n+'_SOSS/spectrum/SOSS_ORDER1_R100.csv',index_col=0);lc=g1(n,'Stage4_sci/*/*/*LCData.h5');ld=lc['exotic-ld_quad'][:]
    dl=np.median(w-MAP[x])*1e3;f=np.where(m,np.nan,f).astype(float);n0=20
    def dep(k,l):
        y=f[n0:,k];md=np.nanmedian(y,0);y=np.where(np.isnan(y),md*np.nanmedian(y/md,1)[:,None],y).sum(1);y/=np.median(y);tt=t[n0:];p=batman.TransitParams();p.t0=o['t0_bmjd'];p.per=PER[n];p.a=o['a_rs'];p.inc=o['inc'];p.ecc=0.;p.w=90.;p.u=list(map(float,l));p.limb_dark='quadratic';p.rp=o['rp'];M=batman.TransitModel(p,tt);T=M.light_curve(p);p.rp+=1e-4;D=(M.light_curve(p)-T)/(p.rp**2-o['rp']**2);r=y-pd.Series(y).rolling(21,center=True,min_periods=1).median().values;kk=abs(r)<5*1.4826*np.median(abs(r));a=np.linalg.lstsq(np.stack([T,T*(tt-tt.mean()),D],1)[kk],y[kk],rcond=None)[0];return (a[2]/a[0]+o['rp']**2)*1e6
    ok=np.array([i not in bad for i in x]);rows=[];wn=w+cor[x]*1e-3
    for i,(a,b_) in enumerate(zip(c.wave_low,c.wave_hig)):
        k1=np.flatnonzero((w>=a)&(w<b_)&ok);k2=np.flatnonzero((wn>=a)&(wn<b_)&ok)
        if len(k1)<2 or len(k2)<2: continue
        d1,d2=dep(k1,ld[i]),dep(k2,ld[i]);e=2*c['rp/rs'].iloc[i]*.5*(c['rp/rs_err_low'].iloc[i]+c['rp/rs_err_hih'].iloc[i])*1e6;rows.append((.5*(a+b_),d2-d1,(d2-d1)/e,e,d1))
    r=np.array(rows);red=r[:,0]>2.14;bl=r[:,0]<=2.14;j=np.argmax(abs(r[:,2]))
    print('%-10s label const %+.2f nm, bins %d of %d | <2.14: rms %.0f ppm, max %.2f sigma | >2.14: rms %.0f ppm, mean %+.1f, max %.0f ppm, max %.2f sigma | largest %.2f sigma at %.3f um | over 1 sigma: %s | chi2 of change %.2f; median bin error %.0f'%(n,dl,len(r),len(c),r[bl,1].std(),abs(r[bl,2]).max(),r[red,1].std(),r[red,1].mean(),abs(r[red,1]).max(),abs(r[red,2]).max(),r[j,2],r[j,0],[(round(z[0],3),round(z[1]),round(z[2],2)) for z in r if abs(z[2])>1],(r[:,2]**2).sum(),np.median(r[:,3])),flush=True)
wa=np.sort(np.loadtxt(glob.glob(R+'records/published_spectra/raw/zenodo_14193061*/unpacked/Data_reduction_Ahsoka/*/Ahsoka_Transmission_Spectra/*order1_LDfitPixelLevel*')[0])[:,0])[::-1];best=[]
for p in np.arange(245.60,246.0,.005):
    L=past(np.arange(-10,2060.),p);xx=np.interp(wa,L[::-1],np.arange(-10,2060.)[::-1]);best.append((np.std(xx-np.arange(len(wa))),p,np.median(xx-np.arange(len(wa)))))
print('Ahsoka WASP-17b pixel labels: against PASTASOSS, best',min(best),'| against map: sd of column residual',np.std(np.interp(wa,MAP[::-1],X[::-1])-np.arange(len(wa))))
