"""exoTEDRF 2.5 PCAReconstructStep emulated on our exoTEDRF-like Stage 1-2 cube (proc_raw.py variant Es): PCA as
soss_stability_pca (full 32x2048 frame, samples=pixels, features=integrations), plot like the paper's
stability_pca_<det>.png, then remove one component k (k=2..5) or {2,3}, re-extract with the same box and fit.
usage: pca_on_E.py DET"""
import glob, json, sys, h5py
import numpy as np
import batman
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
W = P + "/scratch/wasp96b_gap/out"
sys.path.insert(0, P + "/scratch/par/w96_stage1/scripts")
import measure as M
DET = sys.argv[1]; M.DET = DET
cube = np.load(f"{W}/raw/{DET}_Es_cube.npy").astype(np.float64)
dat = np.load(f"{W}/raw/{DET}_Es.npz"); ypos, t = dat["ypos"], dat["t"]
n, ny, nx = cube.shape
# exoTEDRF badpixstep spatial part: deepframe pixels deviating >= 15 sigma from the median of a 5-pixel x box are
# replaced, in every integration, by the median of that box (same frame); negatives set to 0
from scipy.ndimage import median_filter as _mf
deep = np.median(cube, 0)
bm = _mf(deep, size=(1, 5)); bs = np.sqrt(_mf((deep - bm) ** 2, size=(1, 5)))
badsp = np.abs(deep - bm) >= 15 * np.maximum(bs, 1e-6)
print(DET, "spatial outliers replaced:", int(badsp.sum()))
for i in range(n):
    rep = _mf(cube[i], size=(1, 5))
    cube[i][badsp] = rep[badsp]
cube[cube < 0] = 0
D = P + "/data/inhouse_reductions/WASP-96b"
s3 = sorted(glob.glob(f"{D}/{DET}/Stage3/S3_*"))[-1]
masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
with h5py.File(glob.glob(f"{s3}/*/S3_*SpecData.h5")[0]) as f:
    x, wave = f["x"][:], f["wave_1d"][:]
lc = M.ours_lc(glob.glob(f"{D}/{DET}/Stage4_pub/*/*/S4_*LCData.h5")[0]); lo, hi = lc["lo"].min(), lc["hi"].max()
sel = (wave >= lo) & (wave < hi) & ~np.isin(x, masked); cols = x[sel]
u = M.stagger_quad([lo], [hi])[0]
f_th = M.theirs_lc(np.array([lo]), np.array([hi]))["flux"][0]
z = np.zeros(n, bool)
p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = M.PUB_ORBIT["t0"], M.PERIOD, 0.119, M.PUB_ORBIT["a"], M.PUB_ORBIT["inc"], 0.0, 90.0
p.limb_dark, p.u = "quadratic", list(u)
tm = batman.TransitModel(p, t).light_curve(p); tt = t - t.mean()
X = np.vstack([np.ones_like(tt), tt, (1 - tm) / (1 - tm.min())]).T
def ratio(a, b):
    r = a / b; r = r / np.median(r); k = np.ones(n, bool); k[0] = False
    c, *_ = np.linalg.lstsq(X[k], r[k], rcond=None); res = r[k] - X[k] @ c
    cov = np.linalg.inv(X[k].T @ X[k]) * res.var(ddof=3)
    return c[2] * 1e6, np.sqrt(cov[2, 2]) * 1e6, res.std() * 1e6
eu = np.minimum(ypos + 4, ny); el = np.maximum(ypos - 4, 0)
upw = np.floor(eu).astype(int); loww = np.ceil(el).astype(int)
def white(c):
    tot = np.zeros(n)
    for xx in cols:
        s = c[:, loww[xx]:upw[xx], xx].sum(1) + (eu[xx] % 1) * c[:, upw[xx], xx] + (1 - el[xx] % 1) * c[:, loww[xx] - 1, xx]
        tot += s
    return tot
Xp = cube.reshape(n, -1).T
Xc = Xp - Xp.mean(0, keepdims=True)
U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
var = S**2 / (S**2).sum()
print(DET, "var", " ".join(f"{v:.2e}" for v in var[:8]), "| frac non-PC1", " ".join(f"{v:.2f}" for v in var[1:8] / var[1:].sum()))
K = 6
fig, ax = plt.subplots(K, 2, figsize=(12, 10))
for k in range(K):
    ax[k, 0].plot(Vt[k], "k-"); ax[k, 0].text(0.02, 0.8, f"{var[k]:.2e} | {var[k] / var[1:].sum():.2f}", transform=ax[k, 0].transAxes)
    m = (U[:, k] * S[k]).reshape(ny, nx); ax[k, 1].imshow(m, aspect="auto", origin="lower", vmin=np.percentile(m, 1), vmax=np.percentile(m, 99))
fig.savefig(f"{W}/pca_on_E_{DET}.png", dpi=70, bbox_inches="tight")
w0 = white(cube); d0 = M.fit(t, w0, z, u); A0 = ratio(w0, f_th)
print(f"{DET} Es no PCA: white {d0:.1f}  -paper {d0 - M.fit(t, f_th, z, u):+.1f}  ratio/paper transit {A0[0]:+.1f} +- {A0[1]:.1f} rms {A0[2]:.1f}")
yc = np.array([(np.arange(ny)[:, None] * np.where(np.abs(np.arange(ny)[:, None] - ypos[None]) < 4, fr, 0)[:, cols]).sum() /
               np.where(np.abs(np.arange(ny)[:, None] - ypos[None]) < 4, fr, 0)[:, cols].sum() for fr in cube])
for rm in ([1], [2], [3], [4], [1, 2]):
    R = Xp.copy()
    for k in rm:
        R -= np.outer(U[:, k] * S[k], Vt[k])
    wr = white(R.T.reshape(n, ny, nx)); d = M.fit(t, wr, z, u); A = ratio(wr, f_th)
    cy = [f"{np.corrcoef(Vt[k], yc)[0, 1]:+.2f}" for k in rm]
    print(f"  remove PC{[k + 1 for k in rm]} (corr y {cy}): depth change {d - d0:+.1f}  -> -paper {d - M.fit(t, f_th, z, u):+.1f}; ratio/paper transit {A[0]:+.1f} +- {A[1]:.1f} rms {A[2]:.1f}")
