"""Demonstrate that the -69/-109 ppm of mast_default/pca_remove.py (NRS1 PC2/PC3) come from single-integration
components made by the NaN -> global-median fill: rerun that emulation exactly, and for each removed PC print the
white-flux change at the PC's dominant integration and the depth with and without that integration masked."""
import glob, json, sys, h5py
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
DET = "nrs1"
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
t = np.concatenate([fits.getdata(f, "INT_TIMES")["int_mid_BJD_TDB"] for f in files]).astype("<f8")
bad = ((dq & 1) > 0).any(0)
n, ny, nx = sci.shape
nanm = ~np.isfinite(sci); sci[nanm] = np.nanmedian(sci)
tr = median_filter(np.argmax(np.median(np.where(bad[None], 0, sci), 0), axis=0), size=21, mode="mirror")
rel = np.arange(ny)[:, None] - tr[None, :]; ap = (np.abs(rel) <= 4) & ~bad
u = M.stagger_quad([lo], [hi])[0]
X = sci.reshape(n, -1).T; Xc = X - X.mean(0, keepdims=True)
U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
white = lambda c: (c * ap[None]).sum((1, 2))
w0 = white(sci); z = np.zeros(n, bool)
d0 = M.fit(t, w0, z, u)
for k in range(1, 5):
    R = (X - np.outer(U[:, k] * S[k], Vt[k])).T.reshape(sci.shape)
    w1 = white(R)
    j = int(np.argmax(np.abs(Vt[k])))
    dw = (w1 / w0 - 1) * 1e6
    others = np.delete(dw, j)
    mk = z.copy(); mk[j] = True
    print(f"PC{k+1}: dominant int {j} (v={Vt[k][j]:+.2f}); white flux change there {dw[j]:+.0f} ppm, elsewhere rms {others.std():.1f} ppm |"
          f" depth change all ints {M.fit(t, w1, z, u) - d0:+.1f}; with int {j} masked in both {M.fit(t, w1, mk, u) - M.fit(t, w0, mk, u):+.1f} ppm")
