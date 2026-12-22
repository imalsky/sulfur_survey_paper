import sys, glob, h5py, numpy as np, json, pandas as pd
sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/nirspec_a/frozen/code/reduction_pipeline')
import reduce as R
P='/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/'
for t,dets in [('WASP-39b',['nrs1','nrs2']),('HAT-P-26b',['nrs1','nrs2']),('TOI-1130b',['nrs1','nrs2']),('WASP-96b',['nrs1','nrs2']),('HAT-P-12b',['nrs1']),('WASP-166b',['nrs1'])]:
  for d in dets:
    s=R.load_settings(t,d)
    lcf=glob.glob(P+f'{t}/{d}/Stage4_sci/S4_*/ap*/*LCData.h5')
    h=h5py.File(lcf[0])
    tm=h['time'][()]; m=h['mask'][()]
    cad=np.median(np.diff(tm))*86400
    spec=pd.read_csv(P+f"{t}/spectrum/{ 'G395M' if s['mode']=='G395M' else 'G395H'}_{d.upper()}_R100.csv")
    print(t,d,'nch',h['data'].shape,'nint',len(tm),'cad %.1f s'%cad,'dur h %.2f'%((tm[-1]-tm[0])*24),'masked',m.sum(),'spec n',len(spec),
      'ramp',s['ramp'],'tilt',s['tilt_events'],'rem',s['removed_integrations'],'spot',s['spot_windows'],'maskedwl',s['masked_wavelengths_um'],'band',s['fit_band_um'],
      'ldw',h['exotic-ld_quad_white'].shape, 'wave',h['wave_low'][0],h['wave_hi'][-1])
