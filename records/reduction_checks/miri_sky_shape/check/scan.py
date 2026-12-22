import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
s=star('WASP-39b'); wl=s['wl']
bl=np.load(W+'out/jw01053009001_03103_00001.npz'); hi=np.load(glob.glob(W+'out/jw07487011*npz')[0])
def fr(z): return frame(z['mean']*GAIN/z['flat'])
B=fr(bl);H=fr(hi)
for i in range(1,12):
    p=W+f'out/jw01053004001_03103_{i:05d}.npz'
    A=fr(np.load(p)); 
    print(i,end=' ')
    for a,b in((5,6),(8,10),(11,12)):
        r=(wl>=a)&(wl<b); c=np.nanmean(A[:,r],1); k=np.nanmean(B[:,r],1); print('| pk',COLS[np.nanargmax(c)],'%.0f'%np.nanmax(c), 'sky %.0f'%np.nanmean(k),'edge',np.round([np.nanmean(c[:5]),np.nanmean(c[-6:])],0),end=' ')
    print()
