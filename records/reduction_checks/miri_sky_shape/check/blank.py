import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
s=star('WASP-39b'); w=weights(s); wl=s['wl']
print('Neff pixels (sum w):',[round(float(np.nanmedian(w.sum(0)[(wl>=a)&(wl<b)])),2) for a,b in BANDS])
for lab in('flat','noflat'):
    print('==',lab,' excess % of sky (weighted by WASP-39b optimal weights)')
    for p in sorted(glob.glob(W+'out/jw*.npz')):
        z=np.load(p); 
        if 'jw01053004' in p or 'jw01281' in p or 'jw01033' in p or 'jw02783001' in p or 'jw0128' in p or 'jw02667' in p: continue
        g=GAIN/(z['flat'] if lab=='flat' else 1)
        S,V,B=excess(z['mean']*g,z['err']*g,w); N=w.sum(0)
        o=[]
        for a,b in BANDS:
            r=(wl>=a)&(wl<b)&np.isfinite(S)&np.isfinite(B); d=(N*B)[r].sum()
            o.append('%+.2f(%.2f)'%(100*S[r].sum()/d,100*np.sqrt(V[r].sum())/d))
        r=(wl>7)&(wl<8)
        print(p.split('/')[-1][:18],'ng%3d ni%3d bg7-8 %7.1f'%(z['ngroups'],z['nints'],np.nanmedian(B[r])),*o)
