import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
ref=star('WASP-80b'); wl=ref['wl']; F={}
for v in('jw09033001001','jw09033002001'):
    a=[]
    for f in sorted(glob.glob(W+f'out/{v}*npz')):
        z=np.load(f); a.append(frame(z['mean']*GAIN/z['flat']))
    a=np.nanmean(a,0); F[v]=a-clipmean(a,bgmask())[0]
for lo,hi in((5,6),(8,9)):
    r=(wl>=lo)&(wl<hi)
    for v in F: print(lo,v,np.round(np.nanmean(F[v][:,r],1)[4:46],1))
