"""What the ERS archive (Zenodo 7709712) holds that bears on the box, background file and 1/f method."""
import glob, h5py, numpy as np
Z="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_7709712_WASP-39b_SOSS_ERS/unpacked/zenodo_upload/zenodo_upload"
M=np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/model_background256.npy")
print("our model",M.shape,np.nanpercentile(M,[1,50,99]))
for f in sorted(glob.glob(Z+"/7_MISC/7.1*/*.npy")):
    try: d=np.load(f)                       # pickles are refused
    except ValueError as e: print(f.split("/")[-1],"pickled:",e); continue
    b,m=d[0].astype(float),d[1].astype(float); print(f.split("/")[-1],d.shape,d.dtype,"bkg pct",np.nanpercentile(b,[1,50,99]).round(4),"med pct",np.nanpercentile(m,[1,50,99]).round(3))
    if b.shape==M.shape:
        for nm,BB in (("as is",b),("flipud",b[::-1]),("fliplr",b[:,::-1])):
            r=BB/M; ok=np.isfinite(r); print("   ",nm,"ratio to our model: median %.6g, 1-99%% %.6g..%.6g, corr %.6f"%(np.median(r[ok]),*np.percentile(r[ok],[1,99]),np.corrcoef(BB[ok],M[ok])[0,1]))
for f in sorted(glob.glob(Z+"/2_STELLAR_SPECTRA/2.1*/README*"))+[Z+"/3_LIGHT_CURVES/3.1_WHITE_LIGHT_CURVES/README.txt"]: print("==",f.split("/")[-1]); print(open(f).read())
for f in sorted(glob.glob(Z+"/2_STELLAR_SPECTRA/2.1*/*.h5"))+sorted(glob.glob(Z+"/4_TRANSMISSION_SPECTRA/*order_1.h5"))+sorted(glob.glob(Z+"/1_REDUCTION/1.1*/*.h5")):
    with h5py.File(f) as h: print(f.split("/")[-1],{k:h[k].shape for k in h if hasattr(h[k],"shape")})
