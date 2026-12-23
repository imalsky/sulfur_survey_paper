# order 2 depth on its own orbit against order 1's orbit, every visit with both orders
from t1130_lib import *
import t1130_lib as l
IN=R+'data/inhouse_reductions/';P={'WASP-39b':4.0552941,'WASP-96b':3.4252602,'WASP-107b':5.7214875,'HAT-P-12b':3.21305992,'TOI-1130b':4.074554}
for v,per in P.items():
    l.PER=per;b=h5py.File(sorted(glob.glob(IN+v+'_SOSS/order2/Stage3/*/*/*SpecData.h5'))[-1]);f=b['optspec'][:];f=f.reshape(len(f),-1).astype(float);m=(b['optmask'][:]!=0).reshape(f.shape);f=np.where(m,np.nan,f);t=b['time'][:].astype(np.float64);w=b['wave_1d'][:].astype(float);o=json.load(open(IN+v+'_SOSS/orbit.json'))['detectors'];lc=h5py.File(sorted(glob.glob(IN+v+'_SOSS/order2/Stage4_sci/*/*/*LCData.h5'))[-1]);c=pd.read_csv(IN+v+'_SOSS/spectrum/SOSS_ORDER2_R100.csv',index_col=0);y=summ(f,np.flatnonzero((w>.64)&(w<.85)))[20:];T=t[20:];ld=np.nanmean(lc['exotic-ld_quad'][:],0);out=[]
    k=abs(y-pd.Series(y).rolling(21,center=True,min_periods=1).median().values)<.01
    for q in ('order2','order1'):
        z=(o[q]['t0_bmjd'] if q=='order2' else o['order2']['t0_bmjd'],o[q]['a_rs'],o[q]['inc']);r0=o['order2']['rp'];M=l.tr(T,r0,*z,ld);d=(l.tr(T,r0+1e-4,*z,ld)-M)/((r0+1e-4)**2-r0**2);B=np.stack([M,M*(T-T.mean()),d,M*(np.arange(len(T))>=197)*(v=='TOI-1130b')],1)[:,:4 if v=='TOI-1130b' else 3];s=np.linalg.lstsq(B[k],y[k],rcond=None)[0];out.append((s[2]/s[0]+r0**2)*1e6)
    e=(2*c['rp/rs']*.5*(c['rp/rs_err_low']+c['rp/rs_err_hih'])*1e6);print('%-10s own orbit %.0f, order 1 orbit %.0f: change %+.0f ppm; bin error %.0f, band mean error %.0f'%(v,*out,out[1]-out[0],e.median(),(e**-2.).sum()**-.5))
