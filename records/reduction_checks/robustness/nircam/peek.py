import h5py,glob,numpy as np
D="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions"
for t in ["HD189733b_F444W","WASP-80b_F444W","WASP-107b_F444W","GJ3470b_F322W2"]:
    f=glob.glob(f'{D}/{t}/nrcalong/Stage4_sci/S4_*/ap*/*LCData.h5')[0]
    with h5py.File(f) as h:
        d=h['data'][()]; m=h['mask'][()]; e=h['err'][()]; tm=h['time'][()]
        mb=m.astype(bool)
        print(t,d.shape,'dt s',np.median(np.diff(tm))*86400,'masked',m.sum(),'nonfinite flux',np.logical_not(np.isfinite(d)).sum(),'nonfinite at mask',np.logical_not(np.isfinite(d[mb])).sum(),'white masked',h['mask_white'][()].sum(), 'tmin',tm[0],tm[-1])
        print(' wave',h['wave_low'][0],h['wave_hi'][-1])
        print(' masked per int (top):',np.sort(m.sum(0))[-5:], 'masked per chan',m.sum(1)[:10])
