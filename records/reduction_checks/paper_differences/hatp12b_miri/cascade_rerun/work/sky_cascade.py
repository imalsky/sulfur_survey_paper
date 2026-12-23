"""Sky left under the trace by CASCADe's documented background (row median of cols 12-19 and 52-59), from the survey's blank skies; writes rows_Asky.npz (rows_A with it removed) and the depth effect per bin."""
import numpy as np,score as S,fast as f
W=S.W+'/work'; P='/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/miri_blank_skies/blank_skies.npz'
z=np.load(P,allow_pickle=True); print({k:z[k].shape for k in z.files}); 
from scipy.ndimage import uniform_filter1d
g=z['n_groups']; use=np.flatnonzero((g>=75)&(g<=300)); print('blanks',z['name'][use],g[use]); sky=z['sky'][use].astype(float); d=dict(np.load(W+'/rows_A.npz')); c=d['trace']; cols=np.arange(72)
box=np.array([np.clip(4.5-abs(cols-c[r]),0,1) for r in range(416)])
side=np.nanmedian(np.concatenate([sky[:,:,12:20],sky[:,:,52:60]],2),2); ex=np.empty((len(use),416))
for i in range(len(use)):
    q=sky[i]/side[i][:,None]-1; m=np.isfinite(q); ex[i]=np.nansum(np.where(m,q,0)*box,1)/np.maximum((m*box).sum(1),1e-9)
E=uniform_filter1d(np.nan_to_num(ex),25,axis=1); e=np.median(E,0); r=np.arange(150,391,30); print('rows',r,'\nexcess %',(100*e[r]).round(2),'\nper blank at 9.5um %',(100*E[:,262]).round(2))
b=np.load('/scratch/imalsky/h12_cascade/ext_mast.npz')['bkg']; print('bkg',b.shape); B=np.median(b.reshape(b.shape[0],b.shape[1],-1),2); add=e*np.median(B,0)*box.sum(1)
F=np.median(d['flux'],0); w=d['wave0009']; dep=18300*add/F
for x in(5.1,6,7,8,9,9.5,9.9): k=int(np.nanargmin(abs(w-x))); print(x,'sky/pix %.0f star %.0f left %.2f depth +%.0f ppm'%(np.median(B,0)[k],F[k],add[k],np.nanmean(dep[k-3:k+4])))
dd=dict(d); dd['flux']=d['flux']-e*B*box.sum(1); np.savez(W+'/rows_Asky.npz',**dd)
bins=np.array([np.nansum(f.weights(np.where(np.isfinite(w),w,0),x-.1,x+.1)*np.nan_to_num(add))/np.nansum(f.weights(np.where(np.isfinite(w),w,0),x-.1,x+.1)*F)*18300 for x in S.pw]); s=S.sel; print('per bin',bins[s].round(0)); print('median %.0f slope %.1f ppm/um; 9-10 um %.0f'%(np.median(bins[s]),np.polyfit(S.pw[s],bins[s],1,w=1/S.perr[s])[0],bins[(S.pw>9)&(S.pw<10)].mean()))
