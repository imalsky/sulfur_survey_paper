"""Which columns made each record background image, which frame it is, and is it flat-fielded?"""
import glob, sys, itertools, numpy as np
from astropy.io import fits
W=sys.argv[1]; D=glob.glob(W+'/rec/Ext*1_*')[0]+'/'; np.set_printoptions(linewidth=200,precision=3,suppress=True)
G=lambda k:(np.load(D+k+'_science.npy').astype(float),np.load(D+k+'_bkd.npy').astype(float))
with fits.open(glob.glob(D+'*calints.fits')[0]) as h: cal=np.where(h['DQ'].data&1,np.nan,h['SCI'].data.astype(float))
a=np.load(W+'/results/aux.npz'); fl=a['flat']; X=np.load(W+'/results/cube.npy',mmap_mode='r'); med=np.nanmedian(X[200:],0)
def match(raw,nm):  # raw: rows 140-392 or so, in DN/s; compare with record frames
    r=np.arange(5,250); c=np.arange(12,60); d=np.nanstd((raw[r][:,c]-cal[:,140:394][:,r][:,:,c]),axis=(1,2)); i=np.nanargmin(d); m=np.nanmedian(cal,0)[140:394][r][:,c]
    q=raw[r][:,c]-m; mad=lambda v:1.4826*np.nanmedian(abs(v-np.nanmedian(v)))
    print(nm,'best single frame of seg002',i,'std %.3f (median over frames %.3f); against the segment median: MAD %.3f, sum ratio %.4f'%(d[i],np.nanmedian(d),mad(q),np.nansum(raw[r][:,c])/np.nansum(m)))
    f=fl[r][:,c]; ok=np.isfinite(f)&np.isfinite(q)&(f>.8)&(f<1.2); 
    for lab,t in (('flat-fielded',m),('not flat-fielded',m*f)): 
        side=np.r_[0:12,36:48]; v=(raw[r][:,c]/t)[:,side]; print('    ratio to',lab,'segment median, side columns: MAD %.4f median %.4f'%(mad(v),np.nanmedian(v)))
# SPARTA
s,b=G('SPARTA'); s,b=s[140:394],b[140:394]; k=.159*3.1
match((s+b)/k,'SPARTA')
for L,R in itertools.product(((10,24),(11,24),(10,25)),((47,61),(48,61),(47,60))):
    c=np.r_[L[0]:L[1]+1,R[0]:R[1]+1]; m=s[:,c].mean(1); print('SPARTA cols',L,R,'mean of sci: max |.| %.2e of bkd'%np.nanmax(abs(m/b[:,20])),'| median per side-median instead %.2e'%np.nanmax(abs(np.median(s[:,c],1)/b[:,20])))
# Eureka
s,b=G('Eureka!'); s,b=s.T[::-1],b.T[::-1]   # rows 140..392, columns 11..59
full=np.full((254,72),np.nan); full[:253,11:60]=(s+b)/(15.904*3.1); match(full,'Eureka!')
for l,r in itertools.product(range(22,27),range(45,50)):
    c=np.r_[0:l-11+1,r-11:49]; y=(s+b)[:,c]; m=np.array([0.]*253)
    for j in range(253):
        v=y[j]
        while True:
            q=v-v.mean(); w=np.mean(abs(np.ediff1d(q))); i=abs(q).argmax()
            if w>0 and abs(q[i])>5*w: v=np.delete(v,i)
            else: break
        m[j]=v.mean()
    d=m/b[:,20]-1; 
    if np.median(abs(d))<2e-3: print('Eureka! cols 11-%d and %d-59: median |diff| %.2e, rows equal to 1e-5: %d of 253'%(l,r,np.median(abs(d)),(abs(d)<1e-5).sum()))
# Tiberius: a straight line
s,b=G('Tiberius'); s,b=s[140:394],b[140:394]; match(s,'Tiberius'); g=np.where(b[:,20]>0)[0]; print('Tiberius rows with a background',g.min()+140,g.max()+140,'deviation from a line',np.abs(np.diff(b[g],2,axis=1)).max())
res=[]
for o in range(8,16):
  for w in (8,9,10,11,12):
    for c0 in (35,36,37):
      for h in (0,1):
        c=np.r_[c0-o-w+1:c0-o+1,c0+o+h:c0+o+w+h]
        if c.min()<5 or c.max()>66: continue
        d=[]
        for j in g[5:-5:4]:
            p=np.polyfit(c,s[j,c],1); d.append(abs(np.polyval(p,[20,36,52])/b[j,[20,36,52]]-1).max())
        res.append((np.median(d),c[0],c[w-1],c[w],c[-1],np.mean(np.array(d)<1e-4)))
print('Tiberius windows, best:',*sorted(res)[:6],sep='\n  ')
e=[b[j,[14,36,58]] for j in g]; print('Tiberius slope over 44 columns, percent of level, median by 1/5 of rows',[round(float(np.median([(x[2]-x[0])/x[1]*100 for x in q])),2) for q in np.array_split(np.array(e),5)])
