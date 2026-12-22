import sys; sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/nirspec_a')
import rlib as L, numpy as np
v=L.load_visit('WASP-39b','nrs1')
for var in ['ref','std']:
    d=L.read_lc(f'lc/WASP-39b_nrs1_{var}.h5')
    print(var,'flux diff max rel',np.nanmax(abs(d['flux']/v['flux']-1)),'mask diff',(d['mask']!=v['mask']).sum(), 'err ratio med',np.nanmedian(d['err']/v['err']),'white',np.nanmedian(d['wflux']/v['wflux']))
    lc=dict(v); 
    for k in ['flux','err','mask','time']: lc[k]=d[k]
    r=L.fit_all(v,lc=lc,steps=v['step_times'])
    dd=(r['depth']-v['prod_depth'])*1e6
    print(' vs prod depth: mean %.1f std %.1f'%(dd.mean(),dd.std()),'err ratio',np.median(r['err']/v['prod_err']))
