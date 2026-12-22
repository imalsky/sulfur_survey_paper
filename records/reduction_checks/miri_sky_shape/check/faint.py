"""faint-star exposures: profile = k*PSF(WASP-80b) + c*e*sky; e from long-ramp blanks of other programmes. args PREFIX..."""
import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
LONG=['jw01053009001','jw02783002001','jw03548005001','jw02961002001','jw07487011001','jw07487008001','jw09033005001','jw09033006001']
def fr(p):
    z=np.load(p); g=GAIN/z['flat']; return frame(z['mean']*g),frame(z['err']*g)
s=star('WASP-80b'); wl=s['wl']; m=bgmask()
def shape(tag): a,_=fr(glob.glob(W+f'out/{tag}*npz')[0]); b,_=clipmean(a,m); return a/b-1
for pre in sys.argv[1:]:
    e=np.nanmean([shape(q) for q in LONG if q[:7]!=pre[:7]],0)
    fs=sorted(glob.glob(W+f'out/{pre}*npz')); a=np.nanmean([fr(f)[0] for f in fs],0); er=np.sqrt(np.nansum([fr(f)[1]**2 for f in fs],0))/len(fs)
    b,_=clipmean(a,m); d=a-b
    print('==',pre,len(fs))
    for lo,hi in BANDS+[(12,13)]:
        r=(wl>=lo)&(wl<hi)
        if r.sum()<3: continue
        y=np.nanmean(d[:,r],1); ey=np.sqrt(np.nansum(er[:,r]**2,1))/r.sum(); sky=np.nanmean(b[r]); P=np.nanmean(s['med'][:,r]/s['opt'][r],1); E=np.nanmean(e[:,r],1)*sky
        # shift of the PSF: derivative term
        out=[]
        for lab,c in(('all',np.arange(1,48)),('ap+4',np.arange(16,35))):
            A=np.stack([P,np.gradient(P),np.gradient(np.gradient(P)),E],1)[c]/ey[c,None]; k,_,_,_=np.linalg.lstsq(A,y[c]/ey[c],rcond=None); q=y[c]/ey[c]-A@k; f=max(1,np.sqrt(q@q/(len(c)-4))); sg=np.sqrt(np.diag(np.linalg.inv(A.T@A)))*f
            out.append(f'{lab}: c={k[3]:+.2f}+-{sg[3]:.2f} star={k[0]:.1f}+-{sg[0]:.1f} chi2r {f*f:.1f}')
        print((lo,hi),'sky %.0f'%sky,'box sum %.1f pred resid %.1f'%(y[20:31].sum(),E[20:31].sum()),' | '.join(out))
