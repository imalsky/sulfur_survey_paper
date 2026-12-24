"""Eureka! 0.9's own Stage 5 code (fit_channel, dynesty) on one channel of our light curves without the row step, set up as Xue et al. state.
usage: old_fit.py FLT CH OUTDIR [NLIVE TOL]"""
import os,sys,glob,types
os.environ["SETUPTOOLS_SCM_PRETEND_VERSION"]="0.9"; os.environ["MPLBACKEND"]="Agg"
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
sys.path.insert(0,P+"scratch/powell_sky/ext/eureka09/src")
import numpy as np, xarray as xr, json
flt,ch,out=sys.argv[1],int(sys.argv[2]),sys.argv[3]; nl=int(sys.argv[4]) if len(sys.argv)>4 else 1024; tol=float(sys.argv[5]) if len(sys.argv)>5 else .1
import types as _t
from unittest.mock import MagicMock
for n in ("celerite","celerite.terms","george","george.kernels","tinygp","tinygp.kernels","starry","theano","theano.tensor","pymc3","pymc3_ext","harmonica","harmonica.rose","harmonica.numpy","fleck","catwoman","catwoman.transitmodel","spiderman","astraeus","astraeus.xarrayIO","svo_filters","svo_filters.svo"):   # models this fit does not use
    try: __import__(n)
    except Exception: sys.modules[n]=MagicMock()
R=P+"scratch/powell_sky/ext/eureka09/src/eureka"
for n,q in (("eureka",R),("eureka.S5_lightcurve_fitting",R+"/S5_lightcurve_fitting")):   # skip the package __init__ files, which load Stages 1-4
    m_=_t.ModuleType(n); m_.__path__=[q]; sys.modules[n]=m_
v_=_t.ModuleType("eureka.version"); v_.version="0.9"; sys.modules["eureka.version"]=v_
from eureka.S5_lightcurve_fitting import s5_fit
from eureka.lib.readEPF import Parameters
F={"444":P+"data/inhouse_reductions/HD209458b_F444W/superseded_20261223_225033/nrcalong/Stage4_pub/S4_*/ap5_bg15/*LCData.h5","322":P+"data/inhouse_reductions/HD209458b_F322W2/superseded_20261223_200511/nrcalong/Stage4_pub/S4_*/ap9_bg14/*LCData.h5"}
T0={"444":59889.72649,"322":59893.25125}[flt]; TR={"444":990,"322":1176}[flt]
d=np.load(f'lc{flt}.npz'); t=d['time'][TR:].astype(float)-T0; f=d['data'][ch][TR:].astype(float); e=d['err'][ch][TR:].astype(float); m=d['mask'][ch][TR:].astype(bool)
wl=float((d['wave_low'][ch]+d['wave_hi'][ch])/2)
f=np.ma.masked_where(m,f); e=np.ma.masked_where(m,e); k=np.ma.mean(f); f/=k; e/=k
od=f"{out}/{flt}_{ch}_{nl}_{tol}_{os.environ['BND']}_{os.environ['SMP']}/"; os.makedirs(od,exist_ok=True)
open(od+"S5.epf","w").write(f"""rp 0.12 'free' 0.05 0.2 U
per 3.52474859 'fixed' 0 0 U
t0 0.0 'fixed' 0 0 U
time_offset 0 'independent'
inc 86.74 'fixed' 0 0 U
a 8.84 'fixed' 0 0 U
ecc 0.0 'fixed' 0 1 U
w 90. 'fixed' 0 180 U
limb_dark 'kipping2013' 'independent'
u1 0.05 'free' 0 1 U
u2 0.3 'free' 0 1 U
c0 1.0 'free' 0.95 1.05 U
c1 0.0 'free' -0.1 0.1 U
scatter_mult 1.4 'free' 0.5 3 U
""")
M=types.SimpleNamespace(eventlabel="x",outputdir=od,fit_method=["dynesty"],run_myfuncs=["batman_tr","polynomial"],run_nlive=nl,run_bound=os.environ["BND"],run_sample=os.environ["SMP"],run_tol=tol,ncpu=1,verbose=False,
 isplots_S5=0,multwhite=False,sharedp=False,whitep=False,nints=[len(t)],nspecchan=1,use_generate_ld=None,ld_file=None,interp=False,rescale_err=False,hide_plots=True,recenter_ld_prior=False,testing_model=False,
 wave_low=np.array([wl-.02]),wave_hi=np.array([wl+.02]),spec_hw=8,bg_hw=13,time_units="d",wave_units="micron",time=t,photometry=False,folder=od)
class L:
    def writelog(s,x,mute=False,end="\n"): pass
p=Parameters(od,"S5.epf"); lp,pt=s5_fit.make_longparamlist(M,p,1); z=np.zeros_like(t)
np.random.seed(ch)
import time as tm; a=tm.time()
s5_fit.fit_channel(M,t,f,0,e,"x",p,L(),lp,"d",pt,1,None,z,z,z,z,False)
import pandas as pd
c=glob.glob(od+"*fitparams*.csv"); assert c,os.listdir(od); q=pd.read_csv(c[0]).set_index("Parameter"); r=q.loc["rp"]
print(json.dumps(dict(bnd=os.environ["BND"],smp=os.environ["SMP"],flt=flt,ch=ch,wl=wl,nlive=nl,tol=tol,depth=r["50th"]**2*1e6,e=2*r["50th"]*(r["84th"]-r["16th"])/2*1e6,sm=float(q.loc["scatter_mult","50th"]),sec=round(tm.time()-a))))
