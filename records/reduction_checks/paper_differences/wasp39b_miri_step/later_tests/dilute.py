"""Static light left in the box by the detector's column structure under the sky, measured on the blank sky of obs 2: size against the star, predicted depth change, all rows; and is the structure the same in obs 1, 9 to 0.4 h earlier?"""
import sys,glob; sys.path[:0]=["/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight","/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/mismatch_trace/item1"]
import numpy as np,h5py; from astropy.io import fits; from lcfit5 import s3file
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_MIRI_LRS/uncal/"
s=fits.getdata("obs2/jw02783002001_03103_00001-seg001_mirimage_uncal.fits",1)[...,:72].astype(float); sk=(s[:,98]-s[:,20])/(78*.159)
with fits.open(P+"jw02783001001_04103_00001-seg009_mirimage_uncal.fits",memmap=False) as h: a=h["SCI"].data[-60:]; ob=np.mean([(a[i,98].astype(float)-a[i,20])/(78*.159) for i in range(a.shape[0])],0)
with h5py.File(s3file("W39"),"r") as f: x=f["x"][:].astype(int); w=f["wave_1d"][:].astype(float)
wl=dict(zip(x,w)); W=np.array([wl.get(r,np.nan) for r in range(416)])[:sk.shape[1]]; c=np.arange(72); BG=((c>=11)&(c<25))|((c>=48)&(c<61)); FL={}
for f in sorted(glob.glob("/scratch/imalsky/crds_cache/references/jwst/miri/*flat*")):
    with fits.open(f) as h: 
        if h["SCI"].data.shape[-2:]==(416,72) or h[0].header.get("SUBARRAY","")=="SLITLESSPRISM": FL[f.split("/")[-1]]=h["SCI"].data[...,:72].astype(float)
print("flats",{k:(v.shape,round(float(np.nanstd(v[...,200:280,28:45])),4)) for k,v in FL.items()})
scale=lambda sky,obs:np.nanmean(obs[:,BG],1)/np.nanmean(sky[:,BG],1)
def resid(img): return img-np.nanmean(img[:,BG],1)[:,None]
B=((7,8),(8,9),(9,10),(10,10.5),(10.5,11),(10,11),(5,7))
S=resid(sk.mean(0)); ei=np.array([resid(q) for q in sk]); st=resid(ob)
for hw in (2,5): 
    AP=abs(c-36)<=hw; print(f"box half width {hw}:")
    for a_,b_ in B:
        r=(W>=a_)&(W<b_); F=st[r][:,AP].sum(); q=np.array([e[r][:,AP].sum() for e in ei]); print("   %4.1f-%4.1f um: sky left in the box %+.2f +- %.2f %% of the star; depth bias %+.0f +- %.0f ppm"%(a_,b_,100*q.mean()/F,100*q.std(ddof=1)/len(q)**.5/F,-21000*q.mean()/F,21000*q.std(ddof=1)/10**.5/F))
# same structure in obs 1? columns away from the trace, 44-60 and 11-27, high-pass
r=(W>=8)&(W<11); hp=lambda v:v-np.convolve(np.pad(v,2,mode="edge"),np.ones(5)/5,"valid"); u=np.nanmean(sk.mean(0)[r],0)/np.nanmean(sk.mean(0)[r]); v=np.nanmean(ob[r],0)/np.nanmean(ob[r][:,BG]); far=((c>=11)&(c<26))|((c>=47)&(c<61)); print("odd-even structure, blank sky against obs 1, columns off the trace: correlation %.3f, slope %.3f, size %.4f"%(np.corrcoef(hp(u)[far],hp(v)[far])[0,1],(hp(u)[far]*hp(v)[far]).sum()/(hp(u)[far]**2).sum(),hp(u)[far].std()))
for k,v_ in FL.items():
    f=np.nanmean(v_.reshape(-1,416,72)[0][:sk.shape[1]][r],0); f=f/np.nanmean(f[BG]); print(k,"same against the flat: correlation %.3f slope %.3f; box excess of the flat %.4f, of the sky %.4f"%(np.corrcoef(hp(u)[far],hp(f)[far])[0,1],(hp(u)[far]*hp(f)[far]).sum()/(hp(u)[far]**2).sum(),np.nanmean(f[abs(c-36)<=5])-1,np.nanmean(u[abs(c-36)<=5])/np.nanmean(u[BG])-1))
np.savez("sky2.npz",sk=sk,W=W)
