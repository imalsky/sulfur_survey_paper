"""exoTEDRF-style PCA reconstruction removing ONE component (as arXiv:2604.05049 sec II.1; exoTEDRF stage2.soss_stability_pca: PCA over pixels,
samples=pixels, features=integrations, per-integration mean removed by sklearn). Applied to the MAST default rateints cube (rows 0-31, our Stage 4 columns).
For each removed component j: white depth, 4 wavelength sub-bands, corr of PC time series with y centroid and transit model. usage: pca_remove.py DET"""
import glob, json, sys, h5py, numpy as np, batman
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
sel = (wave >= lo) & (wave < hi) & ~np.isin(x, masked)
cols, w = x[sel], wave[sel]
files = sorted(glob.glob(P + f"/scratch/wasp96b_depth/mast/*{DET}_rateints.fits"))
sci = np.concatenate([fits.getdata(f, "SCI") for f in files])[:, :, cols].astype(float)
dq = np.concatenate([fits.getdata(f, "DQ") for f in files])[:, :, cols]
t = np.concatenate([fits.getdata(f, "INT_TIMES")["int_mid_BJD_TDB"] for f in files]).astype("<f8")
bad = ((dq & 1) > 0).any(0)
n, ny, nx = sci.shape
nanm = ~np.isfinite(sci); sci[nanm] = np.nanmedian(sci)
tr = median_filter(np.argmax(np.median(np.where(bad[None], 0, sci), 0), axis=0), size=21, mode="mirror")
rel = np.arange(ny)[:, None] - tr[None, :]
ap = (np.abs(rel) <= 4) & ~bad
ycen = np.array([(np.arange(ny)[:, None] * np.where(ap, fr, 0)).sum() / np.where(ap, fr, 0).sum() for fr in sci])
u = M.stagger_quad([lo], [hi])[0]
p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = M.PUB_ORBIT["t0"], M.PERIOD, 0.119, M.PUB_ORBIT["a"], M.PUB_ORBIT["inc"], 0.0, 90.0
p.limb_dark, p.u = "quadratic", list(u)
tm = batman.TransitModel(p, t).light_curve(p)
bands = np.array_split(np.argsort(w), 4)
def depths(c):
    out = [M.fit(t, (c * ap[None]).sum(axis=(1, 2)), np.zeros(n, bool), u)]
    for b in bands:
        m = np.zeros(nx, bool); m[b] = True
        uu = M.stagger_quad([w[b].min()], [w[b].max()])[0]
        out.append(M.fit(t, (c * (ap & m[None, :])[None]).sum(axis=(1, 2)), np.zeros(n, bool), uu))
    return out
base = depths(sci)
print(DET, "no PCA: white %.1f | 4 bands %s" % (base[0], np.round(base[1:], 0)))
X = sci.reshape(n, -1).T            # pixels x integrations
Xc = X - X.mean(axis=0, keepdims=True)   # sklearn centers each feature (integration)
U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
var = S**2 / (S**2).sum()
for j in range(6):
    v = Vt[j]
    R = (X - np.outer(Xc @ v, v)).T.reshape(sci.shape)
    d = depths(R)
    cy = np.corrcoef(v, ycen)[0, 1]; ct = np.corrcoef(v, 1 - tm)[0, 1]
    print(f"  remove PC{j+1} (var {var[j]*100:.2f}%, corr y {cy:+.2f}, corr transit {ct:+.2f}): white {d[0]:.1f} ({d[0]-base[0]:+.0f}) | bands {np.round(np.array(d[1:])-np.array(base[1:]),0)}")
