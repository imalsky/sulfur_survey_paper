"""Where does the released custom linearity file (Welbanks record, pmap1084 name) differ from the default? Gain of the linearised ramp by row and column."""
from astropy.io import fits; import numpy as np
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
a=fits.getdata(P+"records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults/MIRI_LRS_ECFs/jwst_miri_linearity_slitless_pmap1084_WASP107b.fits",1)[:,528:944,:72].astype(float); b=fits.getdata("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_linearity_0032.fits",1)[:,528:944,:72].astype(float)
ev=lambda c,s:sum(c[k]*s**k for k in range(5))
u=fits.open(P+"data/inhouse_reductions/WASP-107b_MIRI_LRS/uncal/jw01280001001_04103_00001-seg010_mirimage_uncal.fits",memmap=False)
d=np.median(u["SCI"].data[-60:].astype(float),0); print(d.shape); g0,g1=5,d.shape[0]-2; S=d.copy()
C=(30,33,34,35,36,37,38,39,42); print("percent change of the linearised signal between groups 5 and last-1, custom over default; columns",C)
for r in (385,370,350,330,310,305,300,280,260,240,220,200,180,170):
    q=[100*((ev(a[:,r,c],S[g1,r,c])-ev(a[:,r,c],S[g0,r,c]))/(ev(b[:,r,c],S[g1,r,c])-ev(b[:,r,c],S[g0,r,c]))-1) for c in C]
    h=lambda c:100*((ev(a[:,r,c],(S[0,r,c]+1.001*(S[g1,r,c]-S[0,r,c])))-ev(a[:,r,c],(S[0,r,c]+1.001*(S[g0,r,c]-S[0,r,c]))))/(ev(a[:,r,c],S[g1,r,c])-ev(a[:,r,c],S[g0,r,c]))-(ev(b[:,r,c],(S[0,r,c]+1.001*(S[g1,r,c]-S[0,r,c])))-ev(b[:,r,c],(S[0,r,c]+1.001*(S[g0,r,c]-S[0,r,c]))))/(ev(b[:,r,c],S[g1,r,c])-ev(b[:,r,c],S[g0,r,c])))/.1*100
    print(r,"core signal DN",int(S[g1,r,36]),np.round(q,2),"extra dlnF_out/dlnF_in at core, %:",round(h(36),2))
m=np.abs(a-b).max(0)>0; print("custom pixels: rows",np.where(m.any(1))[0][[0,-1]],"columns",np.where(m.any(0))[0][[0,-1]],"share",m.mean()); print("by 40-row block:",[(k,round(m[k:k+40,30:43].mean(),2)) for k in range(0,416,40)])
