# hot stars: hydrogen lines fitted one at a time and by cross-correlation; columns -> true wavelength
from red2 import *
from scipy.optimize import curve_fit
A=(('jw01536073001_03101_00001-seg001','lte09400-4.00','BD+60 1753'),('jw01539047001_03101_00001-seg001','lte09400-4.00','BD+60 1753 b'),('jw01536072001_03101_00001-seg001','lte07800-4.00','J1757132'),('jw01536074001_03101_00001-seg001','lte08400-4.00','HD 2811'),('jw03279001001_04101_00001-seg005','lte08400-4.00','HD 133112'))
LN=[('Pa',3,n) for n in (9,8,7,6,5)]+[('Br',4,n) for n in (13,12,11,10,8,7)]+[('Pf',5,n) for n in (17,16,15,14,13,12)]
def cen(w,y,l,hw=.009):
    q=(w>l-hw)&(w<l+hw)&np.isfinite(y);x=(w[q]-l)*1e3;v=y[q]/np.nanmedian(y[q])
    f=lambda x,a,b,d,c,s:a+b*x-d/(1+((x-c)/s)**2)
    try: p,cv=curve_fit(f,x,v,p0=[1,0,.05,0,2.5],bounds=([.5,-.1,0,-4,.8],[1.5,.1,1,4,12]))
    except Exception: return np.nan,np.nan,np.nan
    return p[3],np.sqrt(cv[3,3]),p[2]
rows={}
for f,m,lab in A:
    F,p,e,t,_=pix(DL+f+'_nis_x1dints.fits');T=prep(aces(DL+m+'-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits'));d=(past(X,p)-MAP)*1e3;o=[]
    for s,a,n in LN:
        l=H(a,n);c,er,dp=cen(MAP,F,l);cm,_,dm=cen(gr,T,l);x=int(np.argmin(abs(MAP-l)));o.append((l,cm-c,er,dp,dm,d[x]))   # to add to map = model centre - observed centre
    o=np.array(o);rows[lab]=o;k=(o[:,0]>.95)&(o[:,0]<1.75)&(o[:,2]<.3);c0=np.average(o[k,1],weights=np.hypot(o[k,2],.1)**-2.);print('==',lab,'PWCPOS %.3f'%p,'const %.2f (PASTASOSS %.2f)'%(c0,np.mean(o[k,5])))
    for (s,a,n),r in zip(LN,o): print('   %s %2d %.4f um: map needs %+.2f +- %.2f (rel. to const %+.2f) depth %.3f model %.3f | PASTASOSS says %+.2f (rel %+.2f)'%(s,n,r[0],r[1],r[2],r[1]-c0,r[3],r[4],r[5],r[5]-np.mean(o[k,5])))
    show('xcorr rel const',left(MAP+c0*1e-3,F,T,((2.1,2.22),(2.33,2.5),(2.45,2.6),(2.55,2.72),(2.65,2.8))))
