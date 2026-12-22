"""Leftover (ppm of depth, 1 um bands) for other readings of each geometry; SPARTA's columns in its record image."""
import warnings; warnings.filterwarnings('ignore')
from lib import *
from size import line
med=np.load(R/'med.npy'); cen=np.load(R/'geo_Eur.npz')['cen']
def show(lab,G,m,edit=None):
    G.setup(m,cen); 
    if edit is not None: edit(G)
    F,B=G.extract(m); e=line(np.array([G.excess(blank(t,G.flat)[0]) for t in CODE]))[0]; K=e*B; print('%-52s'%lab,[round(1e6*.0211*np.nansum(K[rows(*b)])/np.nansum((F-K)[rows(*b)])) for b in BANDS])
mf=med*FLAT
def fixed(a,b):
    def f(G): G.w[:]=0; G.w[:,a:b]=G.ok[:,a:b]
    return f
show('Eureka! 11-24,48-59 aperture 31-40 (code v0.9)',Geo('Eureka!',np.r_[11:25,48:60],0,True),med)
show('Eureka! as the text: 11-61, 11 or more pixels',Geo('ours',np.r_[11:26,47:62],0,True),med)
show('Eureka! box 31-40',Geo('Eureka!',np.r_[11:25,48:60],0,True),med,fixed(31,41))
show('SPARTA 10-24,47-61 (text)',Geo('SPARTA',np.r_[10:25,47:62],0,True),med)
show('SPARTA 10-20,51-61 (public code today)',Geo('SPARTA',np.r_[10:21,51:62],0,True),med)
show('Tiberius, box 8 px on the trace',Geo('Tiberius',np.r_[14:24,48:58],1,False),mf)
show('Tiberius, columns 32-39',Geo('Tiberius',np.r_[14:24,48:58],1,False),mf,fixed(32,40))
show('Tiberius, columns 32-39, mean not line',Geo('Tiberius',np.r_[14:24,48:58],0,False),mf,fixed(32,40))
show('Tiberius if it had flat-fielded',Geo('Tiberius',np.r_[14:24,48:58],1,True),med)
D=glob.glob(str(W/'rec/Ext*1_*'))[0]+'/'; s,b=(np.load(D+'SPARTA'+q+'.npy')[140:394] for q in('_science','_bkd'))
for a,c in ((np.r_[10:25,47:62],'10-24,47-61'),(np.r_[10:21,51:62],'10-20,51-61'),(np.r_[11:25,48:60],'11-24,48-59'),(np.r_[14:24,48:58],'14-23,48-57')): q=s[:,a].mean(1)/b[:,20]; print('SPARTA image, mean of sci in',c,'/ bkd: median |.| %.2e, median %+.2e'%(np.median(abs(q)),np.median(q)))
