"""Depth change from removing PCA components from the STScI archive rateints, PCA done exactly as exoTEDRF 2.5
pcareconstructionstep / soss_stability_pca does it: full 32x2048 frame, samples=pixels, features=integrations.
White depth: rows +-4 around the trace (as mast_default/white_from_rateints.py) and the 8-row box -4..+3, on our
Stage 4 columns minus the masked ones; fitted with measure.fit (paper orbit, Stagger LD, linear baseline).
Also 4 wavelength sub-bands (rows +-4).  usage: pca_remove_full.py DET"""
import glob, json, sys, h5py
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
sys.path.insert(0, P + "/scratch/par/w96_stage1/scripts")
import measure as M
DET = sys.argv[1]; M.DET = DET
D = P + "/data/inhouse_reductions/WASP-96b"
s3 = sorted(glob.glob(f"{D}/{DET}/Stage3/S3_*"))[-1]
masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
with h5py.File(glob.glob(f"{s3}/*/S3_*SpecData.h5")[0]) as f:
    x, wave = f["x"][:], f["wave_1d"][:]
lc = M.ours_lc(glob.glob(f"{D}/{DET}/Stage4_pub/*/*/S4_*LCData.h5")[0]); lo, hi = lc["lo"].min(), lc["hi"].max()
sel = (wave >= lo) & (wave < hi) & ~np.isin(x, masked)
cols, w = x[sel], wave[sel]
files = sorted(glob.glob(P + f"/scratch/wasp96b_depth/mast/*{DET}_rateints.fits"))
sci = np.concatenate([fits.getdata(f, "SCI") for f in files]).astype(float)
dq = np.concatenate([fits.getdata(f, "DQ") for f in files])
t = np.concatenate([fits.getdata(f, "INT_TIMES")["int_mid_BJD_TDB"] for f in files]).astype("<f8")
n, ny, nx = sci.shape
bad = ((dq & 1) > 0).any(0) | ~np.isfinite(sci).all(0)
cube = sci.copy()
xs = np.arange(nx)
for j in range(ny):
    b = bad[j]
    if b.any() and (~b).sum() > 10:
        for i in range(n):
            cube[i, j, b] = np.interp(xs[b], xs[~b], cube[i, j, ~b])
cube[~np.isfinite(cube)] = np.nanmedian(cube)
badc = bad[:, cols]
tr = median_filter(np.argmax(np.median(np.where(bad[None], 0, sci), 0), axis=0), size=21, mode="mirror")[cols]
rel = np.arange(ny)[:, None] - tr[None, :]
ap9 = (np.abs(rel) <= 4) & ~badc
ap8 = (rel >= -4) & (rel <= 3) & ~badc
u = M.stagger_quad([lo], [hi])[0]
bands = np.array_split(np.argsort(w), 4)
ub = [M.stagger_quad([w[b].min()], [w[b].max()])[0] for b in bands]
z = np.zeros(n, bool)
def depths(c):
    c = c[:, :, cols]
    out = [M.fit(t, (c * ap9[None]).sum((1, 2)), z, u), M.fit(t, (c * ap8[None]).sum((1, 2)), z, u)]
    for b, uu in zip(bands, ub):
        m = np.zeros(len(cols), bool); m[b] = True
        out.append(M.fit(t, (c * (ap9 & m[None])[None]).sum((1, 2)), z, uu))
    return np.array(out)
X = cube.reshape(n, -1).T
Xc = X - X.mean(axis=0, keepdims=True)
U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
base = depths(cube)
print(f"{DET} no removal: white(+-4) {base[0]:.1f}  white(8-row) {base[1]:.1f}  bands {np.round(base[2:], 0)}")
for rm in ([1], [2], [3], [1, 2], [3, 4], [4], [5]):  # 0-based: PC2=[1]
    R = X.copy()
    for k in rm:
        R = R - np.outer(U[:, k] * S[k], Vt[k])
    d = depths(R.T.reshape(n, ny, nx)) - base
    print(f"  remove PC{[k+1 for k in rm]}: white(+-4) {d[0]:+.1f}  white(8-row) {d[1]:+.1f}  bands {np.round(d[2:], 0)}")
