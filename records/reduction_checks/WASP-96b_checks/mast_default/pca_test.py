"""Does a rank-k PCA reconstruction of the (integration x pixel) cube attenuate the transit? MAST default rateints, our Stage 4 columns, rows 0..31.
Reconstruct with the first k singular components (mean included), then white depth of the +-4 row box. usage: pca_test.py DET"""
import glob, json, sys, h5py, numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1/scripts")
import measure as M
DET = sys.argv[1]; M.DET = DET
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"; D = P + "/data/inhouse_reductions/WASP-96b"
s3 = sorted(glob.glob(f"{D}/{DET}/Stage3/S3_*"))[-1]
masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
with h5py.File(glob.glob(f"{s3}/*/S3_*SpecData.h5")[0]) as f:
    x, wave = f["x"][:], f["wave_1d"][:]
lc = M.ours_lc(glob.glob(f"{D}/{DET}/Stage4_pub/*/*/S4_*LCData.h5")[0]); lo, hi = lc["lo"].min(), lc["hi"].max()
cols = x[(wave >= lo) & (wave < hi) & ~np.isin(x, masked)]
files = sorted(glob.glob(P + f"/scratch/wasp96b_depth/mast/*{DET}_rateints.fits"))
sci = np.concatenate([fits.getdata(f, "SCI") for f in files])[:, :, cols].astype(float)
dq = np.concatenate([fits.getdata(f, "DQ") for f in files])[:, :, cols]
t = np.concatenate([fits.getdata(f, "INT_TIMES")["int_mid_BJD_TDB"] for f in files]).astype("<f8")
bad = ((dq & 1) > 0).any(0) | (~np.isfinite(sci)).any(0)
sci = np.where(np.isfinite(sci), sci, 0.0) * (~bad)[None]
tr = median_filter(np.argmax(np.median(sci, 0), axis=0), size=21, mode="mirror")
rel = np.arange(sci.shape[1])[:, None] - tr[None, :]
ap = (np.abs(rel) <= 4) & ~bad
u = M.stagger_quad([lo], [hi])[0]
def depth(c): return M.fit(t, (c * ap[None]).sum(axis=(1, 2)), np.zeros(len(t), bool), u)
n = sci.shape[0]; A = sci.reshape(n, -1)
mu = A.mean(0)
U, S, Vt = np.linalg.svd(A - mu, full_matrices=False)
print(DET, "no PCA:", round(depth(sci), 1), " singular values (rel):", np.round(S[:6] / S[0], 4))
for k in (1, 2, 3, 5, 10, 20):
    R = (mu + (U[:, :k] * S[:k]) @ Vt[:k]).reshape(sci.shape)
    print(f"  mean + {k:2d} components: white depth {depth(R):.1f}")
