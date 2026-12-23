# SOSS order 1: leftover of the CRDS wavemap 0022 (per detector column) against PASTASOSS at the visit's pupil wheel angle, BT-Settl, PHOENIX-ACES, the solar atlas (HSRS) and hydrogen lines
import sys;sys.path.insert(0,'/scratch/imalsky/eureka13_env/lib/python3.12/site-packages/pastasoss')
import numpy as np,glob,h5py,json,warnings,pickle;warnings.filterwarnings('ignore')
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d as gf
import importlib.util
sp=importlib.util.spec_from_file_location('wavecal','/scratch/imalsky/eureka13_env/lib/python3.12/site-packages/pastasoss/wavecal.py')
src=open(sp.origin).read().replace('str(files(__package__).joinpath(\n        "data/','("/scratch/imalsky/eureka13_env/lib/python3.12/site-packages/pastasoss/data/').replace('.json")\n    )','.json")\n    ').replace('order1.json"),','order1.json")')
import types;wc=types.ModuleType('wavecal');sys.modules['wavecal']=wc
src=src.replace('from importlib.resources import files','')
import re
src=re.sub(r'REFERENCE_WAVECAL_MODELS = \{.*?\n\}\n','REFERENCE_WAVECAL_MODELS={k:"/scratch/imalsky/eureka13_env/lib/python3.12/site-packages/pastasoss/data/jwst_niriss_gr700xd_wavelength_model_%s.json"%v for k,v in (("order1","order1"),("order2","order2_002"))}\n',open(sp.origin).read().replace('from importlib.resources import files',''),flags=re.S)
exec(compile(src,'wavecal','exec'),wc.__dict__)
R='/home/imalsky/VULCAN_Project/sulfur_survey_paper/';DL='/scratch/imalsky/tmp_redend/dl/'
MAP=fits.getdata('/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_wavemap_0022.fits',1)[20:-20,20:-20].mean(0).astype(float);M20=fits.getdata('/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_wavemap_0020.fits',1)[20:-20,20:-20].mean(0).astype(float)
def past(x,p,o='order1'): return wc.get_wavelengths(np.asarray(x,float),p,wc.get_wavecal_meta_for_spectral_order(o))
X=np.arange(2048);WIN=((.87,1.0),(1.0,1.2),(1.2,1.35),(1.42,1.6),(1.6,1.78),(1.95,2.15),(2.15,2.3),(2.3,2.45),(2.45,2.6))
VIS={'WASP-39b':(5485,4.45,5500,4.5),'WASP-96b':(5540,4.42,5500,4.5),'WASP-107b':(4425,4.63,4400,4.5),'WASP-166b':(6050,4.34,6100,4.5),'TOI-1130b':(4360,4.55,4400,4.5),'HAT-P-12b':(4650,4.6,4700,4.5)}
def visit(n):
    f=glob.glob(R+f'data/inhouse_reductions/{n}_SOSS/exotedrf/secondpass/pipeline_outputs_directory/Stage3/*_box_spectra_fullres.fits')[0];h=fits.open(f);w=.5*(h['Wave Low O1'].data[0]+h['Wave Up O1'].data[0]).astype(float);F=np.nanmedian(h['Flux O1'].data[20:200],0).astype(float)
    u=glob.glob(R+f'data/inhouse_reductions/{n}_SOSS/uncal/*uncal.fits')+glob.glob(R+f'data/inhouse_reductions/{n}_SOSS/uncal/*/*uncal.fits');p=fits.getheader(u[0])['PWCPOS'] if u else None
    return w,F,p,h[0].header
def pix(f):   # pipeline x1dints -> flux per column
    h=fits.open(f);e=[x for x in h if x.name in('EXTRACT1D','COMBINE1D') and (x.header.get('SPORDER') in (1,None))][0].data;p=h[0].header['PWCPOS'];w=np.array(e['WAVELENGTH'],float);y=np.array(e['FLUX'],float)
    if w.ndim>1: w=np.nanmedian(w,0);y=np.nanmedian(y,0)
    g=np.isfinite(w)&(w>0);w,y=w[g],y[g];pw=past(X,p);c=np.interp(w,pw[::-1],X[::-1]);k=np.round(c).astype(int);F=np.full(2048,np.nan);F[k]=y;return F,p,np.abs(c-k).max(),h[0].header['TARGPROP'],len(w)
if __name__=='__main__':
    np.set_printoptions(linewidth=200,precision=3,suppress=True)
    print('map0022-map0020 nm max',np.abs(MAP-M20).max()*1e3)
    x0=[int(np.argmin(abs(MAP-w))) for w in (.9,1.1,1.28,1.5,1.7,2.05,2.17,2.22,2.3,2.375,2.45,2.525,2.6,2.7,2.76)]
    print('wavelength        ',MAP[x0]);print('column            ',np.array(x0))
    for p in (245.76,245.80,245.85,245.90): d=(past(X,p)-MAP)*1e3;print('PASTASOSS-map nm at PWCPOS',p,d[x0],'minus its 0.9-2.1 um mean:',(d-d[(MAP>.9)&(MAP<2.1)].mean())[x0])
    for n in VIS:
        w,F,p,h=visit(n);s=np.nanmedian(w-MAP[:len(w)]);print(n,'columns',len(w),'exoTEDRF label minus map: const %.4f nm, spread %.2e'%(s*1e3,np.nanmax(abs(w-MAP[:len(w)]-s))*1e3),'PWCPOS',p)
    for f in sorted(glob.glob(DL+'*x1dints.fits')+glob.glob(DL+'*c1d.fits')): F,p,e,t,n=pix(f);print(f.split('/')[-1][:14],t,p,'n',n,'column rounding error %.3f'%e,'finite',np.isfinite(F).sum())
