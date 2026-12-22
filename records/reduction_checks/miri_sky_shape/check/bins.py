import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
import csv
LONG=['jw01053009001','jw02783002001','jw03548005001','jw02961002001','jw07487011001','jw07487008001','jw04818010001','jw09033005001','jw09033006001']
s=star('WASP-39b'); wl=s['wl']; w=weights(s); R=[]
for tag in LONG:
    z=np.load(glob.glob(W+f'out/{tag}*npz')[0]); g=GAIN/z['flat']; S,V,B=excess(z['mean']*g,z['err']*g,w); R.append(S/B)
R=np.array(R)
for lo in np.arange(5,10,.25):
    r=(wl>=lo)&(wl<lo+.25)&np.isfinite(R).all(0); f=np.array([21000e0*(x[r]*s['sky'][r]).sum()/s['opt'][r].sum() for x in R]); print('%.2f mean %4.0f median %4.0f sd %3.0f sem %3.0f'%(lo,f.mean(),np.median(f),f.std(ddof=1),f.std(ddof=1)/3),np.round(f).astype(int), 'rows',ROWS[r].min(),ROWS[r].max())
