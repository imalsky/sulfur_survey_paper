"""Depth change per band: weighted residue / star, with each visit's own weights and sky; per blank -> scatter."""
import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
LONG=['jw01053009001','jw02783002001','jw03548005001','jw02961002001','jw07487011001','jw07487008001','jw04818010001','jw09033005001','jw09033006001']
MID=['jw02950004001','jw04818014001','jw04818012001','jw01274013001','jw06620008001','jw06045002001','jw03557016001']
SH=['jw04496012001','jw04497007001','jw04498014001']
def E(tag,flat=True):
    z=np.load(glob.glob(W+f'out/{tag}*npz')[0]); g=GAIN/(z['flat'] if flat else 1); return z,g
def pdepth(t):
    return {'WASP-39b':0.0214,'HAT-P-12b':0.0190,'WASP-107b':0.0205,'WASP-80b':0.0294,'HD209458b':0.0146}[t]
for t in('WASP-39b','HAT-P-12b','WASP-107b','WASP-80b','HD209458b'):
    s=star(t); wl=s['wl']; w=weights(s); N=w.sum(0)
    print('==',t,'depth change ppm at depth',pdepth(t),' ctr',s['ctr'],'  bands',BANDS[:5])
    for grp,L in(('long',LONG),('mid',MID),('short',SH)):
        A=[]
        for tag in L:
            try: z,g=E(tag)
            except IndexError: continue
            S,V,B=excess(z['mean']*g,z['err']*g,w,c=s['ctr'])
            o=[]
            for a,b in BANDS[:5]:
                r=(wl>=a)&(wl<b)&np.isfinite(S)&np.isfinite(B)&(s['opt']>0)
                # residue per row = e*N*sky_star ; band flux = sum of rows
                f=(S/B)[r]*s['sky'][r]; o.append(1e6*pdepth(t)*f.sum()/s['opt'][r].sum())
            A.append(o); 
            if t=='WASP-39b' or grp=='long' and t=='HAT-P-12b': print('   ',tag,int(z['ngroups']),np.round(o,0))
        A=np.array(A); print(grp,'mean',np.round(A.mean(0),0),'sd',np.round(A.std(0,ddof=1),0))
