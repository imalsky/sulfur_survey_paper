"""Run the real CASCADe (master 46f9845, v1.2.14) serially on a set of 1D row spectra.
usage: run_cascade.py ROWS_NPZ TAG CUT TIME_ORDER FWHM(0/1) POS(0/1) MAP [key=value ...]
ROWS_NPZ: wave0006, wave0009 [row], flux, err [int,row], dq [int,row], t [int], pos [int], fwhm [int]."""
import os, sys, shutil, pathlib
W='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight'; X='/scratch/imalsky/h12_cascade'
rows,tag,cut,order,fw,po,wmap=sys.argv[1:8]; extra=dict(a.split('=',1) for a in sys.argv[8:])
rd=f'{X}/data/{tag}'; ini=f'{X}/init/{tag}'; sv=f'{X}/results/{tag}'
for d in (rd,ini,sv): shutil.rmtree(d,ignore_errors=True); os.makedirs(d)
os.environ.update(CASCADE_WARNINGS='off',CASCADE_STORAGE_PATH=f'{X}/storage',CASCADE_DATA_PATH=f'{X}/data/',CASCADE_SAVE_PATH=f'{X}/results/',
    CASCADE_INITIALIZATION_FILE_PATH=f'{X}/init/',CASCADE_SCRIPTS_PATH=f'{X}/storage/',CASCADE_LOG_PATH=f'{X}/storage/',MPLBACKEND='Agg',CONDA_PREFIX=X)
for p in ('work/shim','dl/cascade_repo'): sys.path.insert(0,f'{W}/{p}')
import numpy as np
from astropy.io import fits
d=np.load(rows); n,nr=d['flux'].shape
name='HAT-P-12b'; sp=f'{rd}/JWST/MIRILRS/{name}/SPECTRA'; os.makedirs(sp)
w=d['wave'+wmap]; ok=np.isfinite(w)&(w>3.95)
ph=fits.PrimaryHDU(); ph.header['INTSTART']=1; ph.header['INTEND']=n; ph.header['TARGNAME']=name
hl=[ph,fits.BinTableHDU.from_columns([fits.Column(name='int_mid_BJD_TDB',format='D',array=d['t'])],name='INT_TIMES')]
for i in range(n):
    hl.append(fits.BinTableHDU.from_columns([fits.Column(name=c,format=f,array=a) for c,f,a in (('WAVELENGTH','D',w[ok]),('FLUX','D',d['flux'][i][ok]),('FLUX_ERROR','D',d['err'][i][ok]),('DQ','J',d['dq'][i][ok].astype(np.int32)))],name='EXTRACT1D',ver=i+1))
fits.HDUList(hl).writeto(f'{sp}/hatp12b_x1dints.fits')
for k,fn,c in (('pos','target_trace_position.fits','POSITION'),('fwhm','target_FWHM.fits','FWHM')):
    v=d[k]; m=float(np.median(v)); h=fits.PrimaryHDU(); h.header['MEDPOS' if k=='pos' else 'MEDFWHM']=m
    fits.HDUList([h,fits.BinTableHDU.from_columns([fits.Column(name=c,format='D',array=v-m)])]).writeto(f'{sp}/{fn}')
nb=extra.get('nboot','100')
cfg=f"""[CASCADE]
cascade_save_path = {sv}/
cascade_use_multi_processes = False
cascade_max_number_of_cpus = 1
cascade_number_of_data_servers = 1
cascade_verbose = False
cascade_save_verbose = False
[PROCESSING]
processing_compress_data = True
processing_sigma_filtering = {extra.get('sig','4.0')}
processing_nfilter = 5
processing_stdv_kernel_time_axis_filter = 0.4
processing_nextraction = 1
processing_determine_initial_wavelength_shift = False
processing_extend_roi = [1.0, 1.0, 1.0, 1.0]
processing_rebin_number_time_steps = 1
processing_rebin_factor_spectral_channels = 1.05
processing_auto_adjust_rebin_factor_spectral_channels = False
processing_spectral_rebin_type = grid
[CPM]
cpm_lam0 = {extra.get('lam0','1.0e-3')}
cpm_lam1 = {extra.get('lam1','1.0e6')}
cpm_nlam = 180
cpm_optimal_regularization_criterium = {extra.get('crit','gcv')}
cpm_rgcv_gamma = 0.5
cpm_deltapix = {extra.get('dpix','7')}
cpm_ncut_first_integrations = {cut}
cpm_ncut_last_integrations = {extra.get('last','None')}
cpm_nbootstrap = {nb}
cpm_boot_window = 1
cpm_add_time = True
cpm_add_time_model_order = {order}
cpm_add_position = {bool(int(po))}
cpm_add_position_model_order = 1
cpm_add_fwhm = {bool(int(fw))}
cpm_add_fwhm_model_order = 1
cpm_add_spot_profile = False
cpm_spot_offset = 0.0
cpm_spot_width = 0.001
cpm_spot_profile_power = 2.0
cpm_regularize_depth_correction = {extra.get('regdc','True')}
cpm_reg_type_depth_correction = derivative
cpm_lam0_depth_correction = 1.0e-2
cpm_lam1_depth_correction = 1.0e7
cpm_nlam_depth_correction = 180
cpm_sigma_mse_cut = 5.0
cpm_number_of_sub_chunks_per_load = 300
[MODEL]
model_type = batman
model_type_limb_darkening = exotethys
model_limb_darkening = {extra.get('ld','quadratic')}
model_stellar_models_grid = {extra.get('grid','Stagger_2018')}
model_calculate_limb_darkening_from_model = {extra.get('ldcalc','True')}
model_limb_darkening_coeff = {extra.get('ldc','[0.0, 0.0]')}
model_nphase_points = 10000
model_phase_range = 0.5
model_apply_dilution_correcton = False
[INSTRUMENT]
instrument_observatory = JWST
instrument = MIRILRS
instrument_filter = P750L
[OBSERVATIONS]
observations_type = TRANSIT
observations_mode = STARING
observations_data = SPECTRUM
observations_path = {rd}/
observations_target_name = {name}
observations_id = hatp12b
observations_data_product = x1dints
observations_has_background = False
[OBJECT]
object_name = HAT-P-12b
object_radius = 0.919 Rjup
object_radius_host_star = 0.679 Rsun
object_temperature_host_star = 4650.0 K
object_semi_major_axis = {extra.get('a','0.037')} AU
object_inclination = {extra.get('inc','88.9')} deg
object_eccentricity = 0.0
object_omega = 90.0 deg
object_period = {extra.get('per','3.21305762')} d
object_ephemeris = {extra.get('t0','2460103.0957120')} d
object_kmag = 10.108 Kmag
object_metallicity_host_star = {extra.get('feh','-0.29')} dex
object_logg_host_star = 4.61 dex(cm / s2)
object_distance = 142.0 pc
[CATALOG]
catalog_use_catalog = False
catalog_name = EXOPLANETS.ORG
catalog_update = False
"""
open(f'{ini}/run.ini','w').write(cfg)
import cascade
print('cascade',cascade.__version__,'from',cascade.__file__)
np.random.seed(int(extra.get('seed','1')))
from cascade.TSO.TSO import TSOSuite
tso=TSOSuite(); tso.execute('reset'); tso.execute('initialize','run.ini',path=ini+'/')
for c in ('load_data','subtract_background','filter_dataset','check_wavelength_solution','calibrate_timeseries','save_results'):
    tso.execute(c); print('did',c,flush=True)
s=tso.exoplanet_spectrum
b,q=s.spectrum_bootstrap,s.spectrum
g=lambda v:np.ma.filled(np.ma.array(getattr(v,'value',v),dtype=float),np.nan)
o=dict(wave=g(b.wavelength),depth=g(b.data),err=g(b.uncertainty),wave1=g(q.wavelength),depth1=g(q.data),err1=g(q.uncertainty),
  unit=str(b.data.unit) if hasattr(b.data,'unit') else '',alpha=np.asarray(tso.calibration_results.regularization,float))
try: o['ld']=np.asarray(tso.model.limbdarkning_coefficients[1],float); o['ldw']=np.asarray(tso.model.limbdarkning_coefficients[0],float)
except Exception as e: print('ld not saved',e)
np.savez(f'{W}/work/res/{tag}.npz',cfg=cfg,argv=np.array(sys.argv),**o)
shutil.rmtree(rd); shutil.rmtree(sv)
print('done',tag)
