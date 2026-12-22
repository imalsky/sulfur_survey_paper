"""Sign of the SOSS wavelength correction in exoTEDRF: do_ccf of each release, with its caller's sign, on a known error and on our WASP-39b spectrum."""
import ast,sys,glob,re,numpy as np,h5py
from scipy.signal import butter,filtfilt,correlate
from scipy.interpolate import interp1d
from scipy.ndimage import gaussian_filter1d as gf
V={'2.0.0':'/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/lib/python3.10/site-packages/exotedrf/stage3.py','2.1.0':'/home/imalsky/tmp/exo21/exotedrf-2.1.0/exotedrf/stage3.py','2.3.0':'/scratch/imalsky/w96on/env/lib/python3.11/site-packages/exotedrf/stage3.py'}
def get(v):
    s=open(V[v]).read(); fn=[n for n in ast.parse(s).body if getattr(n,'name','')=='do_ccf'][0]
    ns=dict(np=np,butter=butter,filtfilt=filtfilt,correlate=correlate,interp1d=interp1d); exec(ast.get_source_segment(s,fn),ns)
    sign=set(re.findall(r'^\s+wave1d_o1 ([+-])= wave_shift',s,re.M)); assert len(sign)==1
    k=1 if sign=={'+'} else -1
    f=ns['do_ccf']
    return lambda w,fl,mo:k*(f(w,fl,np.sqrt(np.abs(fl))*1e-3,mo) if v=='2.0.0' else f(w,fl,mo))
d=np.load('/home/imalsky/VULCAN_Project/vulcan-retrieval/data/stellar/phoenix_bt_settl_m00.npz');T,G,W,FL=[d[k] for k in ('teff_k','logg','wl_um','flux')]
i=np.argmin(abs(T-5485));j=np.argmin(abs(G-4.45)); g=np.arange(.6,3.3,1e-4)
m=gf(np.interp(g,W,FL[i,j]),8.); M=lambda w:np.interp(w,g,m)
true=np.linspace(2.8,.86,1988)  # red to blue, as SOSS is stored
P='/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_SOSS/order1/Stage3/'
with h5py.File(glob.glob(P+'*/ap0_bg0/*SpecData.h5')[0]) as f: w=f['wave_1d'][:];F=np.where(f['optmask'][:]>0,np.nan,f['optspec'][:])[...,0]
s=np.nanmedian(F[:60],0); ok=np.isfinite(s)&(s>0); s=np.interp(np.arange(s.size),np.flatnonzero(ok),s[ok]); w0=w+0.910911e-3 # labels before the shipped correction of -0.911 nm
o=np.argsort(-w0); w0,s=w0[o],s[o]
from scipy.ndimage import median_filter
for v in V:
    f=get(v)
    for e in (1.,-1.,3.):
        lab=true-e*1e-3; c=f(lab,M(true),M(lab)); print(v,f'labels {e:+.0f} nm too blue: release adds {1e3*c:+.2f} nm, error left {e-1e3*c:+.2f} nm')
    c=f(w0,s,M(w0)); print(v,f'WASP-39b real spectrum, uncorrected labels: release would add {1e3*c:+.2f} nm')
hp=lambda y:np.log(y)-gf(np.log(y),12)
for lab,ww in (('shipped',w0-.910911e-3),('uncorrected',w0),('sign reversed',w0+.910911e-3)):
    a=hp(s)[60:-60];a=np.clip(a,-5*a.std(),5*a.std());print(f'{lab:14s} correlation with the stellar model {np.corrcoef(a,hp(M(ww))[60:-60])[0,1]:.3f}')
