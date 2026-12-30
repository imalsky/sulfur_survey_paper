import h5py, numpy as np
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_22896242_HD209458b_NIRCam/unpacked/Zenodo_upload/light curves/HD209_f444w_Eureka_spectroscopic_light_curves.h5"
with h5py.File(P) as h:
    def show(n,o):
        print(n, getattr(o,'shape',None), getattr(o,'dtype',None))
        for k,v in o.attrs.items(): print('   attr',k,str(v)[:200])
    h.visititems(show)
    for k,v in h.attrs.items(): print('root attr',k,str(v)[:300])
    d=h['data'][()]; e=h['err'][()]
    print('wave', h['wave_low'][()], h['wave_hi'][()])
    print('data median per ch', np.nanmedian(d,1)[:5], 'err med', np.nanmedian(e,1)[:5])
    print('err/data', (np.nanmedian(e,1)/np.nanmedian(d,1))[:20])
    # scatter
    s=np.nanstd(np.diff(d[:,1500:2500],axis=1),axis=1)/np.sqrt(2)
    print('ptp scatter/err', (s/np.nanmedian(e[:,1500:2500],1)))
