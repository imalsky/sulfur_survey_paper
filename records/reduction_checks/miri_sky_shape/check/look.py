import numpy as np,sys
for n in sys.argv[1:]:
    z=np.load(f'/home/imalsky/tmp/miri_sky_check/out/{n}.npz')
    m,e,f,w=z['mean'],z['err'],z['flat'],z['wl']
    print(n,z['t0'],int(z['ngroups']),int(z['nints']))
    print('wl col 36',np.round(w[140:394:25,36],2))
    for lab,a in(('noflat',m),('flat',m/f)):
        for lo,hi in((5,6),(6,7),(7,8),(8,9),(9,10),(10,12)):
            rr=np.where((w[:,36]>=lo)&(w[:,36]<hi))[0]
            c=np.nanmean(a[rr],0); b=np.nanmean(np.r_[c[11:25],c[48:60]]); 
            print(lab,lo,'bg %.2f DN/s'%b, 'err%% %.2f'%(100*np.sqrt(np.nansum(e[rr]**2,0)[36])/len(rr)/b),' '.join('%+.1f'%(100*(v/b-1)) for v in c[8:64]))
