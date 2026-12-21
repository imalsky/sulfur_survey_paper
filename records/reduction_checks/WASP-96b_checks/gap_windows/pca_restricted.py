"""Characterize the PCs of the earlier column-restricted emulation (mast_default/pca_remove.py: rows 0-31, our Stage 4
columns only, NaN pixels -> global median): var, correlations with y centroid, width, background, transit; where
the map power sits; best-matching full-frame (exoTEDRF) PC. usage: pca_restricted.py DET"""
import glob, json, sys, h5py
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
DET = sys.argv[1]
D = P + "/data/inhouse_reductions/WASP-96b"
sys.path.insert(0, P + "/scratch/par/w96_stage1/scripts")
import measure as M
M.DET = DET
s3 = sorted(glob.glob(f"{D}/{DET}/Stage3/S3_*"))[-1]
masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
with h5py.File(glob.glob(f"{s3}/*/S3_*SpecData.h5")[0]) as f:
    x, wave = f["x"][:], f["wave_1d"][:]
lc = M.ours_lc(glob.glob(f"{D}/{DET}/Stage4_pub/*/*/S4_*LCData.h5")[0]); lo, hi = lc["lo"].min(), lc["hi"].max()
sel = (wave >= lo) & (wave < hi) & ~np.isin(x, masked); cols = x[sel]
files = sorted(glob.glob(P + f"/scratch/wasp96b_depth/mast/*{DET}_rateints.fits"))
sci = np.concatenate([fits.getdata(f, "SCI") for f in files])[:, :, cols].astype(float)
dq = np.concatenate([fits.getdata(f, "DQ") for f in files])[:, :, cols]
bad = ((dq & 1) > 0).any(0)
n, ny, nx = sci.shape
nanm = ~np.isfinite(sci)
print("NaN pixel-ints:", nanm.sum(), " pixels ever NaN:", nanm.any(0).sum(), " DO_NOT_USE pixels:", bad.sum(),
      " NaN-filled value (global median):", np.nanmedian(sci))
sci[nanm] = np.nanmedian(sci)
tr = median_filter(np.argmax(np.median(np.where(bad[None], 0, sci), 0), axis=0), size=21, mode="mirror")
rel = np.arange(ny)[:, None] - tr[None, :]
ap = (np.abs(rel) <= 4) & ~bad
X = sci.reshape(n, -1).T
Xc = X - X.mean(0, keepdims=True)
U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
var = S**2 / (S**2).sum()
full = np.load(P + f"/scratch/wasp96b_gap/out/pca_archive_{DET}.npz")
reg = {k: full[k] for k in ("ycen", "ywid", "xshift", "bkg", "transit", "time")}
print("var:", " ".join(f"{v:.2e}" for v in var[:8]))
nanpix = nanm.any(0)
for k in range(6):
    m = (U[:, k] * S[k]).reshape(ny, nx)
    pw = m**2
    cc = " ".join(f"{nm} {np.corrcoef(Vt[k], r)[0, 1]:+.2f}" for nm, r in reg.items())
    best = max(range(10), key=lambda j: abs(np.corrcoef(Vt[k], full["pcs"][j])[0, 1]))
    print(f"PC{k+1}: {cc} | power share: NaN-filled {pw[nanpix].sum() / pw.sum():.2f}, DO_NOT_USE {pw[bad].sum() / pw.sum():.2f},"
          f" aperture {pw[ap].sum() / pw.sum():.2f} | best full-frame PC{best + 1} r={np.corrcoef(Vt[k], full['pcs'][best])[0, 1]:+.2f}"
          f" | top pixel share {pw.max() / pw.sum():.2f} at {np.unravel_index(pw.argmax(), pw.shape)}")
    v = Vt[k]
    print("    largest |v| ints:", np.argsort(-np.abs(v))[:6], np.round(v[np.argsort(-np.abs(v))[:6]], 2),
          " NaN count in those ints:", nanm.reshape(n, -1).sum(1)[np.argsort(-np.abs(v))[:6]])
