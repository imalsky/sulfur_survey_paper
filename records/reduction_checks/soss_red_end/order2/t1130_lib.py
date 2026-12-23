import numpy as np,h5py,glob,json,batman,pandas as pd,warnings;warnings.filterwarnings('ignore')
from astropy.io import fits
from scipy.optimize import least_squares
R='/home/imalsky/VULCAN_Project/sulfur_survey_paper/';A=R+'data/inhouse_reductions/TOI-1130b_SOSS';PER=4.074554
def spec(o):
    b=h5py.File(sorted(glob.glob(A+f'/order{o}/Stage3/*/*/*SpecData.h5'))[0]);f=b['optspec'][:];f=f.reshape(f.shape[0],-1).astype(float);m=(b['optmask'][:]!=0).reshape(f.shape);return b['time'][:].astype(np.float64),b['x'][:].astype(int),b['wave_1d'][:].astype(float),np.where(m,np.nan,f)
def summ(f,k): y=f[:,k];md=np.nanmedian(y,0);y=np.where(np.isnan(y),md*np.nanmedian(y/md,1)[:,None],y).sum(1);return y/np.median(y)
def tr(t,rp,t0,a,inc,u):
    p=batman.TransitParams();p.t0=t0;p.per=PER;p.a=a;p.inc=inc;p.ecc=0.;p.w=90.;p.u=[float(u[0]),float(u[1])];p.limb_dark='quadratic';p.rp=rp;return batman.TransitModel(p,t).light_curve(p)
