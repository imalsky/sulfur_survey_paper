import h5py,numpy as np,glob
for t in('WASP-39b','HAT-P-12b','WASP-107b','WASP-80b','HD209458b'):
    p=glob.glob(f'/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/{t}_MIRI_LRS/mirimage/Stage3/S3*/ap5_bg11/*SpecData.h5')[0]
    f=h5py.File(p); m=f['medflux'][:]; w=f['wave_1d'][:]; o=np.nanmedian(f['optspec'][:],0); s=np.nanmedian(f['stdspec'][:],0); b=np.nanmedian(f['skylev'][:],0)
    print(t,p.split('/')[-3],m.shape,f['x'][:3],f['y'][:3],dict(f.attrs).keys().__len__(), 'cent',np.nanmedian(f['centroid_y'][:]))
    for lo in range(5,12):
        r=(w>=lo)&(w<lo+1); print(lo,'opt %.0f std %.0f sky/pix %.0f sky/opt %.4f'%(np.nanmedian(o[r]),np.nanmedian(s[r]),np.nanmedian(b[r]),np.nanmedian(b[r]/o[r])),np.round(np.nanmedian(m[:,r]/np.nansum(m[20:31,r],0),1),3)[[2,8,12,15,18,20,21,22,23,24,25,26,27,28,29,30,32,36,44]])
