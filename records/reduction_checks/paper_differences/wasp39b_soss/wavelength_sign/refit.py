"""WASP-39b SOSS order 1 near 2.0 um: own per-column and per-bin transit fits on the Stage 4 spectra, and where Carter et al.'s gap falls on their own columns."""
import glob,json,os,numpy as np,h5py,batman
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter1d as gf
R='/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_SOSS/'
H='/home/imalsky/tmp/claude-7011/-home-imalsky-VULCAN-Project/84d48c7b-a340-5497-89f1-f72cdfe1aabd/scratchpad/bughunt/H_reductions/dl_carter/o1.h5'
o=json.load(open(R+'orbit.json'))['detectors']['order1']
s4=sorted(glob.glob(R+'order1/Stage4_sci/S4_*'))[-1]
with h5py.File(glob.glob(s4+'/*/S4_*SpecData.h5')[0]) as f: F=np.where(np.squeeze(f['optmask'][:])>0,np.nan,np.squeeze(f['optspec'][:]));w=f['wave_1d'][:];t=f['time'][:];x=f['x'][:].astype(int)
S3=glob.glob(R+'order1/Stage3/*/ap0_bg0/*SpecData.h5')[0]
with h5py.File(S3) as f: F3=np.where(f['optmask'][:]>0,np.nan,f['optspec'][:])[...,0];w3=f['wave_1d'][:];x3=f['x'][:].astype(int)
with h5py.File(glob.glob(s4+'/*/S4_*LCData.h5')[0]) as f: ld=f['exotic-ld_quad'][:];lo=f['wave_low'][:];hi=f['wave_hi'][:]
sci=np.loadtxt(glob.glob(R+'spectrum/SOSS_ORDER1_R100.csv')[0],delimiter=',',skiprows=1) if glob.glob(R+'spectrum/SOSS_ORDER1_R100.csv') else None
P=batman.TransitParams();P.t0=o['t0_bmjd'];P.per=4.0552941;P.a=o['a_rs'];P.inc=o['inc'];P.ecc=0.;P.w=90.;P.rp=o['rp'];P.limb_dark='quadratic';P.u=list(ld[0]);bm=batman.TransitModel(P,t);tt=(t-t.mean())/np.ptp(t)
def fit(y,u):
    P.u=list(u);ok=np.isfinite(y);y=y/np.nanmedian(y);sg=1.4826*np.nanmedian(abs(np.diff(y)))/2**.5
    for _ in range(3):
        def res(p): P.rp=p[0];return ((p[1]+p[2]*tt)*bm.light_curve(P)-y)[ok]/sg
        s=least_squares(res,[o['rp'],1.,0.]);r=np.full(y.size,np.nan);r[ok]=s.fun;st=np.nanstd(r);new=ok&(abs(np.nan_to_num(r))<5*st)
        if new.sum()==ok.sum():break
        ok=new
    c=np.linalg.inv(s.jac.T@s.jac)*np.mean(s.fun**2);return s.x[0]**2*1e6,2*s.x[0]*c[0,0]**.5*1e6
b=lambda k,ex:(w>=lo[k])&(w<hi[k])&np.logical_not(np.isin(x,ex))&(np.isfinite(F).mean(0)>.5)
print('science bins: as shipped | columns 840-846 masked | labels +1.82 nm (Carter ranges masked) | both')
wt=w3+1.821822e-3; mk=np.zeros(w3.size,bool)
for a,c in [[1.2538,1.2556],[2.0015,2.02],[2.2375,2.2394],[2.2966,2.3112]]: mk|=(wt>=a)&(wt<=c)
static=np.isfinite(F).mean(0)<.5
own=(w3>=2.0015)&(w3<=2.02)
print('our mask columns',x3[own][[0,-1]],'after the wavelength fix',x3[mk&(wt>1.9)&(wt<2.1)][[0,-1]])
for k in np.flatnonzero((lo>1.94)&(hi<2.08)):
    out=[]
    for name,ww,FF,ex,m in (('ship',w,F,[],None),('mask',w,F,range(840,847),None),('fix',wt,F3,[],mk),('fix+mask',wt,F3,range(840,847),mk)):
        g=(ww>=lo[k])&(ww<hi[k])&np.logical_not(np.isin(x if ww is w else x3,ex))&(np.isfinite(FF).mean(0)>.5)
        if m is not None:g&=np.logical_not(m)
        if g.sum()==0: out.append('none');continue
        d,e=fit(np.nanmean(FF[:,g],1),ld[k]);out.append(f'{d:.0f}+-{e:.0f} ({g.sum()})')
    print(f'{lo[k]:.4f}-{hi[k]:.4f}',' | '.join(out))
print('columns: x, label, depth, err, out-of-transit flux')
u=ld[np.argmin(abs(.5*(lo+hi)-2.0))]; dep={}
for i in np.flatnonzero((w3>1.95)&(w3<2.06)):
    if np.isfinite(F3[:,i]).mean()>.5: dep[x3[i]]=(w3[i],*fit(F3[:,i],u))
q=np.array([(a,*c) for a,c in dep.items()]); cl=((q[:,1]<1.99)|(q[:,1]>2.024)); base=np.polyfit(q[cl,1]-2,q[cl,2],1,w=1/q[cl,3])
for a in range(832,874,2):
    g=(q[:,0]>=a)&(q[:,0]<a+2)
    if g.any(): z=q[g,2]-np.polyval(base,q[g,1]-2);W=1/q[g,3]**2;print(f'x {a}-{a+1} label {q[g,1].min():.4f}: {np.sum(z*W)/W.sum():+6.0f} +- {W.sum()**-.5:.0f}')
# Carter record: same visit, its own columns and labels
with h5py.File(H) as h: print({k:h[k].shape for k in h}); Wc=h['wave_1d'][:];Fc=h['optspec'][:].squeeze();tc=h['time'][:];xc=h['x'][:].astype(int)
sc=np.nanmedian(Fc[:60],0);hp=lambda y:np.log(y)-gf(np.log(y),12)
def reg(xx,s): z=np.full(2048,np.nan);z[xx]=s;g=np.isfinite(z)&(z>0);return hp(np.interp(np.arange(2048),np.flatnonzero(g),z[g]))
a=reg(x3,np.nanmedian(F3[:60],0))
for nm,B,XX in (('same',reg(xc,sc),xc),('reversed',reg(2047-xc,sc),2047-xc)):
    c=[np.corrcoef(a[300:1300],B[300+k:1300+k])[0,1] for k in range(-40,41)];k=int(np.argmax(c))-40;print(nm,'lag',k,f'corr {max(c):.3f}')
    if max(c)>.7:
        m=dict(zip(XX-k,Wc))
        for c_ in (836,840,843,846,847,850,860,865):print('our column',c_,'our label %.4f, fixed %.4f, Carter label %.4f'%(w3[x3==c_][0],w3[x3==c_][0]+1.8218e-3,m.get(c_,np.nan)))
        g=(Wc>=2.0015)&(Wc<=2.02);print('Carter gap covers our columns',sorted((XX-k)[g])[0],sorted((XX-k)[g])[-1])
        P.t0=o['t0_bmjd']; bm=batman.TransitModel(P,tc if tc[0]<1e5 else tc-2400000.5);tt=(tc-tc.mean())/np.ptp(tc);Q=[]
        for i in np.flatnonzero((Wc>1.95)&(Wc<2.06)):
            if (Fc[:,i]>0).mean()>.9: Q.append(((XX-k)[i],Wc[i],*fit(np.where(Fc[:,i]>0,Fc[:,i],np.nan),u)))
        q=np.array(Q);cl=((q[:,1]<1.99)|(q[:,1]>2.024));base=np.polyfit(q[cl,1]-2,q[cl,2],1,w=1/q[cl,3])
        for A,Bb in ((833,839),(840,846),(847,853),(854,865)):
            g=(q[:,0]>=A)&(q[:,0]<=Bb);z=q[g,2]-np.polyval(base,q[g,1]-2);W=1/q[g,3]**2;print(f"Carter light curves, our columns {A}-{Bb}: {np.sum(z*W)/W.sum():+.0f} +- {W.sum()**-.5:.0f} ppm")
