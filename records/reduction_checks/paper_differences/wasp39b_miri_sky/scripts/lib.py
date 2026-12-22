"""The three published geometries as linear operators on a frame, and the blank skies.

A frame is rows 140-393 by columns 0-71, flat-fielded DN/s. `Geo.extract` returns flux and background per row.
"""
import glob
from pathlib import Path
import numpy as np
W=Path('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/powell_sky'); R=W/'results'
OUT='/home/imalsky/tmp/miri_sky_check/out/'      # the check's blank-sky rate images (read only)
LONG=['jw01053009001','jw02783002001','jw03548005001','jw02961002001','jw07487011001','jw07487008001','jw04818010001','jw09033005001','jw09033006001']
CODE=['jw04818014001','jw07487011001','jw02961002001','jw04818010001','jw03548005001','jw01053009001','jw07487008001']  # what miri_sky.py picks for 100 groups
E_PER_DN=3.1*15.904       # electrons per integration for 1 DN/s
COL=np.arange(72)
aux=np.load(R/'aux.npz'); FLAT=np.where(np.isfinite(aux['flat'])&(aux['flat']>.3),aux['flat'],np.nan); WR=np.nanmedian(aux['wr'][:,34:39],1); WL=np.nanmedian(aux['wl'][:,34:39],1); T=aux['t']
EDGES=np.arange(5,12.01,.25); BANDS=[(a,a+1) for a in range(5,12)]
def rows(lo,hi,w=WR): return np.where((w>=lo)&(w<hi))[0]
def blank(tag,flat=True):
    """Mean rate of one blank sky, rows 140-393; NaN where flagged."""
    with np.load(glob.glob(OUT+tag+'*.npz')[0]) as z: a=z['mean'][140:394].astype(float); f=z['flat'][140:394]; n=int(z['ngroups'])
    a=np.where(np.isfinite(f)&(f>.3),a,np.nan); return (a/f if flat else a),n
def fill(a):
    """NaN pixels of a smooth sky image from the same column's neighbouring rows, relative to the row level."""
    lev=np.nanmedian(a[:,12:60],1)[:,None]; q=a/lev; out=q.copy()
    for r,c in zip(*np.where(np.isnan(q))): out[r,c]=np.nanmedian(q[max(0,r-6):r+7,c]) if np.isfinite(q[max(0,r-6):r+7,c]).any() else 1.
    return out*lev
class Geo:
    """columns of the background, polynomial degree, extraction weights [row, col] (sum of w*P = 1 or a box)."""
    def __init__(s,name,bg,deg,flat): s.name,s.bg,s.deg,s.flat=name,np.array(bg),deg,flat
    def setup(s,med,centre):
        """med: median star frame of the kind this reduction used (flat or not)."""
        s.ok=np.isfinite(med); s.centre=centre; b=s.background(med); d=med-b; s.w=np.zeros_like(d); y=np.arange(len(d))
        for c in range(30,43): g=np.isfinite(d[:,c]); d[:,c]=np.where(g,d[:,c],np.interp(y,y[g],d[g,c]))   # dead pixels of the profile along the dispersion, as both codes do
        d=np.nan_to_num(d)
        for r in range(len(d)):
            if s.name=='Tiberius':
                lo,hi=centre[r]-4,centre[r]+4; s.w[r]=np.clip(np.minimum(COL+.5,hi)-np.maximum(COL-.5,lo),0,1)*s.ok[r]
            else:
                c=int(round(np.median(centre))); a=slice(c-5,c+6-(s.name=='Eureka!')); p=np.zeros(72); p[a]=np.clip(d[r,a],0,None); p/=p.sum()
                v=(d[r,a].sum()*p+b[r])*E_PER_DN+20.**2; q=np.where(p>0,p/v,0)*s.ok[r]; s.w[r]=q/(q*p).sum()
        return s
    def background(s,x):
        """Row background at every column; x [..., row, col], NaN = masked."""
        y=x[...,s.bg]; g=np.isfinite(y)
        if s.deg==0: return np.nanmean(y,-1)[...,None]*np.ones(72)
        c=s.bg-36.; z=np.where(g,y,0); n=g.sum(-1); sx=(g*c).sum(-1); sxx=(g*c*c).sum(-1); sy=z.sum(-1); sxy=(z*c).sum(-1); D=n*sxx-sx**2
        k=(n*sxy-sx*sy)/D; a=(sy-k*sx)/n; return a[...,None]+k[...,None]*(COL-36.)
    def extract(s,x):
        """x [..., row, col] with NaN; a NaN inside the aperture must have been filled except for the static ones."""
        b=s.background(x); return (s.w*np.where(np.isfinite(x),x-b,0)).sum(-1),(b*s.w).sum(-1)/s.w.sum(-1)
    def excess(s,sky):
        """Leftover of a blank sky, as extracted flux per unit of its own background level [row]."""
        q=np.where(s.ok,fill(sky),np.nan); f,b=s.extract(q); return f/b
def geos(): return [Geo('Eureka!',np.r_[11:25,48:60],0,True),Geo('SPARTA',np.r_[10:25,47:62],0,True),Geo('Tiberius',np.r_[14:24,48:58],1,False)]
