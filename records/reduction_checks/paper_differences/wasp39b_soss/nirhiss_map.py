"""Which of our integrations is each nirHiss integration? High-passed white noise of nirHiss chunks correlated with SPOON's."""
import h5py, numpy as np
from scipy.ndimage import median_filter
S="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_7709712_WASP-39b_SOSS_ERS/unpacked/zenodo_upload/zenodo_upload/2_STELLAR_SPECTRA/2.1_ALL_STELLAR_SPECTRA/"
with h5py.File(S+"nirHiss_stellar_spectra.h5") as h: F=h["flux_order_1"][()].astype(float)
with h5py.File(S+"supreme-SPOON_box_stellar_spectra.h5") as h: G=h["flux_order_1"][()].astype(float)
w=lambda F:(lambda q:np.nanmedian(q,1))((F/np.nanmedian(F,0)))
a,b=w(F),w(G); hp=lambda x:x-median_filter(x,9,mode="nearest"); A,B=hp(a),hp(b)
for s in range(0,518,37):
    e=min(518,s+37); c=[np.corrcoef(A[s:e],B[k:k+e-s])[0,1] if k+e-s<=537 else -1 for k in range(max(0,s-2),s+25)]; o=np.argsort(c)[::-1]; print(f"nirHiss {s}-{e}: offset {o[0]+max(0,s-2)-s} corr {c[o[0]]:.2f}; next {o[1]+max(0,s-2)-s} {c[o[1]]:.2f}")
