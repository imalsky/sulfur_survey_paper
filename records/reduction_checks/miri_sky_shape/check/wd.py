import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
LONG=['jw01053009001','jw02783002001','jw03548005001','jw02961002001','jw07487011001','jw07487008001']
m=bgmask(); ref=star('WASP-80b'); wl=ref['wl']
def shape(tag):
    z=np.load(glob.glob(W+f'out/{tag}*npz')[0]); a=frame(z['mean']*GAIN/z['flat']); b,_=clipmean(a,m); return a/b-1
SH=[shape(q) for q in LONG]; own=[]
for q in('jw09033005001','jw09033006001'): own.append(shape(q))
for vis in sys.argv[1:]:
    fs=sorted(glob.glob(W+f'out/{vis}*npz')); C=[]
    for f in fs:
        z=np.load(f); g=frame(GAIN/z['flat']); c=z['cube'].astype(float)[:,ROWS][:,:,COLS].transpose(0,2,1)*g
        med=np.nanmedian(c,0)
        lim=np.nanmedian(abs(c-med),0)*1.48*6+3; c=np.where(abs(c-med)>lim,np.nan,c); c=np.where(np.isfinite(c),c,med); C.append(c)
    C=np.concatenate(C); b=np.nanmean(C[:,m],1); box=np.nansum(C[:,20:31]-b[:,None],1)      # (nt, nrow)
    w=np.nansum(box[:,(wl>5)&(wl<8)],1); print(vis,len(fs),C.shape,'white',np.round(w/np.median(w),2))
    lo=np.where(w/np.median(w)<0.8)[0]; print('low ints',lo)
    if len(lo)==0: continue
    inn=np.zeros(len(w),bool); inn[lo]=True; near=np.logical_not(inn); near[:10]=False; near[max(0,lo[0]-1)]=False; near[min(len(w)-1,lo[-1]+1)]=False
    e=np.nanmean(SH,0); eo=np.nanmean(own,0)
    for a,bb in((5,6),(6,7),(5,7),(7,8),(8,9),(9,10),(8,10),(10,12)):
        r=(wl>=a)&(wl<bb); y=np.nansum(box[:,r],1); O=y[near].mean(); s=y[near].std(ddof=1); I=y[inn].mean(); d=(O-I)/O
        sky=np.nanmean(b[near][:,r],0); R=np.nansum(np.nansum(e[20:31][:,r],0)*sky); R2=np.nansum(np.nansum(eo[20:31][:,r],0)*sky); er=s*np.sqrt(1/inn.sum()+1/near.sum())
        print((a,bb),'box/row %.1f'%(O/r.sum()),'raw mean in-transit drop %.3f+-%.3f'%(d,er/O),' residue frac %.2f'%(R/O),' corrected %.3f+-%.3f'%((O-I)/(O-R),er/(O-R)),' own blank %.3f'%((O-I)/(O-R2)))
