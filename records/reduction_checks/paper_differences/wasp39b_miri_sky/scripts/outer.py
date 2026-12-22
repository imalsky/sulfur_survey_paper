"""Record images against the blanks outside the trace: the left-right difference of the two side windows, percent of the sky, by band."""
import warnings; warnings.filterwarnings('ignore')
from lib import *
D=glob.glob(str(W/'rec/Ext*1_*'))[0]+'/'; ld=lambda k,s:np.load(D+k+s+'.npy').astype(float)
im={'SPARTA (sci + bkd)':((ld('SPARTA','_science')+ld('SPARTA','_bkd'))[140:394],True),'Tiberius (sci)':(ld('Tiberius','_science')[140:394],False)}
e=np.full((254,72),np.nan); e[:253,11:60]=(ld('Eureka!','_science')+ld('Eureka!','_bkd')).T[::-1]; im['Eureka! (sci + bkd)']=(e,True); med=np.load(R/'med.npy'); im['our calints, median']=(med,True); im['our calints x flat']=(med*FLAT,False)
print('columns 50-58 minus 14-22 (equal distances from 36), percent of their mean, by 1 um band 6-7 ... 9-10; star wings cancel if symmetric')
dif=lambda a,b:200*(np.nanmedian(np.nanmean(a[rows(*b)][:,50:59],1))-np.nanmedian(np.nanmean(a[rows(*b)][:,14:23],1)))/(np.nanmedian(np.nanmean(a[rows(*b)][:,50:59],1))+np.nanmedian(np.nanmean(a[rows(*b)][:,14:23],1)))
for fl in (True,False):
    v=np.array([[dif(blank(t,fl)[0],b) for b in BANDS[1:5]] for t in CODE]); print('blanks (7)', 'flat-fielded' if fl else 'not flat-fielded','mean',np.round(v.mean(0),2),'sd',np.round(v.std(0,ddof=1),2),'| obs 2',np.round([dif(blank('jw02783002001',fl)[0],b) for b in BANDS[1:5]],2))
    for k,(a,f) in im.items():
        if f==fl: print('   ',k,np.round([dif(a,b) for b in BANDS[1:5]],2))
b=ld('Tiberius','_bkd')[140:394]; s=[np.median((b[rows(*q),58]-b[rows(*q),14])/b[rows(*q),36])*100 for q in BANDS[1:5]]; print('Tiberius fitted line, change over 44 columns, percent:',np.round(s,2)); G=geos()[2]
for t in ('jw02783002001','jw07487008001','jw03548005001'): q=G.background(fill(blank(t,False)[0])); print('   the same line fitted to blank',t,np.round([np.median((q[rows(*u),58]-q[rows(*u),14])/q[rows(*u),36])*100 for u in BANDS[1:5]],2))
