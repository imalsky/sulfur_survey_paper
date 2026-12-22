"""P3 on the record's own calints segment: absolute level of its Eureka! light curves against a plain and a corrected extraction."""
import warnings; warnings.filterwarnings('ignore')
from lib import *
from astropy.io import fits
from scipy.ndimage import median_filter
import h5py
with fits.open(glob.glob(str(W/'rec/Ext*1_*/*calints.fits'))[0]) as h: x=np.where(h['DQ'].data[:,140:394]&1,np.nan,h['SCI'].data[:,140:394].astype(float)); t2=np.array(h['INT_TIMES'].data['int_mid_BJD_TDB'],float)
st=np.isnan(x).mean(0)>.5; md=median_filter(np.where(np.isnan(x),np.nanmedian(x,0),x),size=(21,1,1),mode='nearest'); s=1.4826*np.nanmedian(abs(x-md),0); x=np.where(np.isnan(x)|(abs(x-md)>5*s),md,x); x[:,st]=np.nan; med=np.nanmedian(x,0)
z=np.load(R/'rec_lc.npz'); t,y=z['Eur_t'],z['Eur_f']; i=np.abs(t[None]-t2[:,None]).argmin(1); print('time match s',abs(t[i]-t2).max()*86400)
np.set_printoptions(linewidth=220,precision=4,suppress=True); ch=[rows(e,e+.25) for e in EDGES[:-1]]; cen=np.load(R/'geo_Eur.npz')['cen']
dead=[int(st[c][:,31:42].sum()) for c in ch]; print('dead pixels per channel',dead)
for lab,bg in(('11-24, 48-59',np.r_[11:25,48:60]),('11-24, 47-59',np.r_[11:25,47:60]),('11-25, 47-59',np.r_[11:26,47:60])):
    G=Geo('Eureka!',bg,0,True).setup(med,cen); F,B=G.extract(x); K=np.median([G.excess(blank(q)[0]) for q in LONG],0)*B
    for l2,q in(('plain',F),('corrected',F-K)):
        r=np.array([np.nanmedian(q[:,c].mean(1)*E_PER_DN/y[k][i]) for k,c in enumerate(ch)]); r/=np.median(r[:8]); print(lab,l2,'\n  ',r)
    print('   1 um: leftover/star %',[round(100*np.nansum(K[:,rows(*b)])/np.nansum(F[:,rows(*b)]),2) for b in BANDS])
np.savez(R/'rec_seg2.npz',med=med)
