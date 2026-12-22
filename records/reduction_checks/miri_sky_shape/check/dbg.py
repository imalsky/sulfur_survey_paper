import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
z=np.load(W+'work/WASP-39b_bands.npz'); C=z['C']; t=z['time']; print(t[:3],t[-1],np.diff(t).min(),np.diff(t).max())
s=star('WASP-39b'); 
b=C[:,20:31,0].sum(1)-11*C[:,bgmask(),0].mean(1); print(np.round(b[::60]/np.median(b),4)); o=np.nanmean(s['oall'][:,(s['wl']>5)&(s['wl']<6)],1); print(np.round(o[::60]/np.median(o),4))
