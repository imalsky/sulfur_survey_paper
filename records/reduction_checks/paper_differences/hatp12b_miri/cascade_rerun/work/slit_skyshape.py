"""The slit visit's own blank-sky exposure (program 6219 obs 2): sky under the trace columns against the side columns used for the sky."""
import numpy as np
from astropy.io import fits
X='/scratch/imalsky/h12_cascade/slit/'; W='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work/'
h=fits.open(X+'bk.fits',memmap=False); p=h[0].header; print(p['TARGPROP'],p['NGROUPS'],p['NINTS'],p['SUBARRAY'],h['SCI'].data.shape)
C=h['SCI'].data[:,:400,285:365].astype(float); D=(h['DQ'].data[:,:400,285:365]&1)>0; C[D]=np.nan; m=np.nanmedian(C,0)
d=np.load(W+'slit_img.npz'); w=d['wave']; c=d['trace']-285; cols=np.arange(80); F=np.median(d['f4.5'],0); sky=np.median(d['sky'],0)
np.set_printoptions(linewidth=220,suppress=True,precision=2)
for x in(6,7,8,8.5,9.1,9.5,9.9,10.3,11):
    r=int(np.nanargmin(abs(w-x))); a=np.arange(r-8,r+9); on=[];sd=[]
    for q in a:
        k=c[q]; on.append(np.nanmedian(m[q][abs(cols-k)<=4.5])); j=((abs(cols-k)>=11)&(abs(cols-k)<=18)&(cols>=19)&(cols<=60)); sd.append(np.nanmean(m[q][j]))
    on,sd=np.mean(on),np.mean(sd); print('%.1f um blank: under trace %.2f side %.2f | star exposure side %.2f | 9 px sky share: from blank %.3f, as subtracted %.3f -> depth effect %.0f / %.0f ppm'%(x,on,sd,sky[r],9*on/F[r],9*sky[r]/F[r],18300*9*on/F[r],18300*9*sky[r]/F[r]))
r=int(np.nanargmin(abs(w-9.5))); print('blank row profile 9.5 um, cols 300-350',np.nanmedian(m[r-8:r+9],0)[15:66])
from scipy.ndimage import uniform_filter1d
on=np.full(400,0.); 
for q in range(100,392): on[q]=np.nanmedian(m[q][abs(cols-c[q])<=4.5])
np.save(W+'slit_blank_on.npy',uniform_filter1d(np.nan_to_num(on),17)); 
