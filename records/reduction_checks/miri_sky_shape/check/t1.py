"""T1/T2 on the kept Stage 3 median frames (sky-subtracted). Blank shape e = mean of long-ramp blanks."""
import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
LONG=['jw01053009001','jw02783002001','jw03548005001','jw02961002001','jw07487011001','jw07487008001','jw09033005001','jw09033006001']
def shape(tag,c=25):
    z=np.load(glob.glob(W+f'out/{tag}*npz')[0]); a=frame(z['mean']*GAIN/z['flat']); b,_=clipmean(a,bgmask(c)); return a/b-1
Es={t:shape(t) for t in LONG}; e=np.nanmean(list(Es.values()),0); np.save(W+'work/eshape.npy',e)
S={t:star(t) for t in('WASP-39b','HAT-P-12b','WASP-107b','WASP-80b','HD209458b')}
wl=S['WASP-39b']['wl']
BB=[(5,6),(6,7),(7,8),(8,9),(9,10),(10,11),(11,12)]
print('e by column (%), 8-10 um:',np.round(100*np.nanmean(e[:,(wl>8)&(wl<10)],1),2))
side=np.r_[0:11,41:49]          # columns 11-21 and 52-59: > 14 px from the trace
def prof(t,a,b):
    s=S[t]; r=(wl>=a)&(wl<b); return np.nanmean(s['med'][:,r]/s['opt'][r],1), np.nanmean(e[:,r]*s['sky'][r]/s['opt'][r],1)
print('T1: slope of (P_star - P_ref) on (e sky/S)_star-(..)_ref over side columns; ref WASP-80b')
for t in('WASP-39b','HAT-P-12b','WASP-107b'):
    for a,b in BB:
        p,x=prof(t,a,b); p0,x0=prof('WASP-80b',a,b); y=(p-p0)[side]; X=np.c_[(x-x0)[side]]
        for tag,XX in(('',X),):
            k=np.linalg.lstsq(XX,y,rcond=None)[0]; res=y-XX@k; er=np.sqrt(res.var(ddof=1)/(XX[:,0]**2).sum())
        print(t,(a,b),'slope %.2f +- %.2f'%(k[0],er),'r=%.2f'%np.corrcoef(y,X[:,0])[0,1])
print('T2: box (+-5) star ratio to WASP-80b, normalised at 5-7')
for t in('WASP-39b','HAT-P-12b','WASP-107b','HD209458b'):
    r0=S[t]['std']/S['WASP-80b']['std']; n=np.nanmedian(r0[(wl>5)&(wl<7)])
    ex=lambda q:np.nansum(e[20:31],0)*S[q]['sky']/S[q]['std']
    d=ex(t)-ex('WASP-80b')
    print(t,'obs-1 %',[round(100*(np.nanmedian(r0[(wl>=a)&(wl<b)])/n-1),2) for a,b in BB],' predicted if present',[round(100*np.nanmedian(d[(wl>=a)&(wl<b)]),2) for a,b in BB])
