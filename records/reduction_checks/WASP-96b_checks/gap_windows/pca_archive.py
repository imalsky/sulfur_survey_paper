"""exoTEDRF-identical PCA (soss_stability_pca: samples=pixels, features=integrations, mean over pixels removed per
integration) on the STScI archive rateints, full 32x2048 frame as exoTEDRF does, for one detector.
Writes the PC time series, var ratios, maps (npz) and a figure like the paper's stability_pca_<det>.png, and the
correlation of each PC with: y centroid, trace width, x shift (cross-correlation), off-trace background level, the
transit model, time, the segment index.  usage: pca_archive.py DET"""
import glob, sys
import numpy as np
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DET = sys.argv[1]
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
OUT = P + "/scratch/wasp96b_gap/out"
files = sorted(glob.glob(P + f"/scratch/wasp96b_depth/mast/*{DET}_rateints.fits"))
sci = np.concatenate([fits.getdata(f, "SCI") for f in files]).astype(float)
dq = np.concatenate([fits.getdata(f, "DQ") for f in files])
t = np.concatenate([fits.getdata(f, "INT_TIMES")["int_mid_BJD_TDB"] for f in files]).astype("<f8")
seg = np.concatenate([np.full(fits.getdata(f, "SCI").shape[0], i) for i, f in enumerate(files)])
n, ny, nx = sci.shape
# bad pixels (DO_NOT_USE in any int): interpolate along x per integration (exoTEDRF badpix uses an x box median)
bad = ((dq & 1) > 0).any(0) | ~np.isfinite(sci).all(0)
cube = sci.copy()
for j in range(ny):
    b = bad[j]
    if b.any() and (~b).sum() > 10:
        xs = np.arange(nx)
        for i in range(n):
            cube[i, j, b] = np.interp(xs[b], xs[~b], cube[i, j, ~b])
cube[~np.isfinite(cube)] = np.nanmedian(cube)
X = cube.reshape(n, -1).T  # pixels x ints
mu = X.mean(axis=0, keepdims=True)
Xc = X - mu
U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
var = S**2 / (S**2).sum()
K = 10
maps = (U[:, :K] * S[:K]).T.reshape(K, ny, nx)
# diagnostics
med = np.median(cube, 0)
tr = np.argmax(med, axis=0)
lit = med.max(0) > 0.2 * np.percentile(med.max(0), 95)
cols = np.where(lit)[0]
yy = np.arange(ny)[:, None]
ap = np.abs(yy - tr[None]) <= 4
w = np.where(ap[None], cube, 0)[:, :, cols]
ycen = (yy * w).sum((1, 2)) / w.sum((1, 2))
ywid = np.sqrt(((yy - ycen[:, None, None]) ** 2 * w).sum((1, 2)) / w.sum((1, 2)))
off = np.abs(yy - tr[None]) >= 9
bkg = np.array([np.median(c[off[:, :] & lit[None, :]]) for c in cube])
spec = w.sum(1)  # n x ncols
ref = np.median(spec, 0)
xs = []
for s in spec:  # x shift via derivative projection
    d = np.gradient(ref)
    xs.append(((s / s.sum() * ref.sum() - ref) * d).sum() / (d * d).sum())
xs = np.array(xs)
flux = spec.sum(1)
import batman
sys.path.insert(0, P + "/scratch/par/w96_stage1/scripts")
import measure as M
p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = M.PUB_ORBIT["t0"], M.PERIOD, 0.119, M.PUB_ORBIT["a"], M.PUB_ORBIT["inc"], 0.0, 90.0
p.limb_dark, p.u = "quadratic", [0.1, 0.1]
tm = batman.TransitModel(p, t - 2400000.5 if t.mean() > 2e6 else t).light_curve(p)
reg = dict(ycen=ycen, ywid=ywid, xshift=xs, bkg=bkg, transit=1 - tm, time=t - t.mean(), seg=seg.astype(float),
           flux_resid=flux / np.polyval(np.polyfit(t - t.mean(), flux / tm, 1), t - t.mean()) / tm)
np.savez(f"{OUT}/pca_archive_{DET}.npz", pcs=Vt[:K], var=var[:K], maps=maps, t=t, mu=mu.ravel(), **reg)
print(DET, "var ratio", " ".join(f"{v:.2e}" for v in var[:K]), "| frac of non-PC1:", " ".join(f"{v:.2f}" for v in var[1:K] / var[1:].sum()))
for k in range(K):
    v = Vt[k]
    cc = " ".join(f"{nm} {np.corrcoef(v, r)[0, 1]:+.2f}" for nm, r in reg.items())
    m = maps[k]
    apsum = np.where(ap, m, 0).sum(); offsum = np.where(off & lit[None], m, 0).sum(); tot = m.sum()
    print(f"PC{k+1}: {cc} | map sum: aperture {apsum:+.3e} off-trace {offsum:+.3e} total {tot:+.3e} | dark cols (x<{cols.min()}) {m[:, :cols.min()].sum():+.3e}")
fig, ax = plt.subplots(K, 2, figsize=(12, 15))
for k in range(K):
    ax[k, 0].plot(Vt[k], "k-"); ax[k, 0].text(0.02, 0.8, f"{var[k]:.2e} | {var[k]/var[1:].sum():.2f}", transform=ax[k, 0].transAxes)
    m = maps[k]; ax[k, 1].imshow(m, aspect="auto", origin="lower", vmin=np.percentile(m, 1), vmax=np.percentile(m, 99))
fig.savefig(f"{OUT}/pca_archive_{DET}.png", dpi=70, bbox_inches="tight")
