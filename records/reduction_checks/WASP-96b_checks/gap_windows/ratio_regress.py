"""Regress the white-light ratio paper/E (E = our exoTEDRF-like Stage 1-2 from raw) on the transit shape and on
detector-state vectors measured from the E cube (y centroid, trace width, x shift, off-trace level, the E cube's
PCA time series 2-5): does any vector the paper could have detrended against carry the transit-shaped ratio?
Prints the transit term with and without each regressor, and each regressor's correlation with the transit.
Also prints the 16-integration binned ratio. usage: ratio_regress.py DET"""
import glob, json, sys, h5py
import numpy as np
import batman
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
sel = (wave >= lo) & (wave < hi) & ~np.isin(x, masked); cols = x[sel]
u = M.stagger_quad([lo], [hi])[0]
dat = np.load(P + f"/scratch/wasp96b_gap/out/raw/{DET}_Es.npz"); t = dat["t"]; ypos = dat["ypos"]
cube = np.load(P + f"/scratch/wasp96b_gap/out/raw/{DET}_Es_cube.npy")[:, :, cols].astype(float)
n, ny, nc = cube.shape
f_E = dat["spec"][:, cols].sum(1)
f_th = M.theirs_lc(np.array([lo]), np.array([hi]))["flux"][0]
yy = np.arange(ny)[:, None]
rel = yy - ypos[cols][None]
ap = np.abs(rel) < 4
w = np.where(ap[None], cube, 0)
ycen = (yy[None] * w).sum((1, 2)) / w.sum((1, 2))
ywid = np.sqrt((((yy[None] - ypos[cols][None, None]) ** 2) * w).sum((1, 2)) / w.sum((1, 2)))
spec = w.sum(1); ref = np.median(spec, 0); dref = np.gradient(ref)
xsh = np.array([((s / s.sum() * ref.sum() - ref) * dref).sum() / (dref * dref).sum() for s in spec])
offl = np.array([np.median(c[np.abs(rel) >= 8]) for c in cube])
Xp = np.load(P + f"/scratch/wasp96b_gap/out/raw/{DET}_Es_cube.npy").reshape(n, -1).T.astype(float)
Xp -= Xp.mean(0, keepdims=True)
_, _, Vt = np.linalg.svd(Xp, full_matrices=False)
p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = M.PUB_ORBIT["t0"], M.PERIOD, 0.119, M.PUB_ORBIT["a"], M.PUB_ORBIT["inc"], 0.0, 90.0
p.limb_dark, p.u = "quadratic", list(u)
tm = batman.TransitModel(p, t).light_curve(p); tt = t - t.mean(); trs = (1 - tm) / (1 - tm.min())
r = f_th / f_E; r = r / np.median(r)
k = np.ones(n, bool); k[0] = False
z = lambda v: (v - v.mean()) / v.std()
regs = dict(ycen=ycen, ywid=ywid, xshift=xsh, offtrace=offl, PC2=Vt[1], PC3=Vt[2], PC4=Vt[3], PC5=Vt[4])
def fitA(extra):
    X = np.vstack([np.ones(n), tt, trs] + [z(regs[e]) for e in extra]).T
    c, *_ = np.linalg.lstsq(X[k], r[k], rcond=None); res = r[k] - X[k] @ c
    cov = np.linalg.inv(X[k].T @ X[k]) * res.var(ddof=X.shape[1])
    return c[2] * 1e6, np.sqrt(cov[2, 2]) * 1e6, res.std() * 1e6, c[3:] * 1e6
A = fitA([])
print(f"{DET} ratio paper/E: transit term {A[0]:+.1f} +- {A[1]:.1f} ppm, rms {A[2]:.1f}")
for e in regs:
    A = fitA([e])
    print(f"  + {e:8s} (corr with transit {np.corrcoef(regs[e], trs)[0, 1]:+.2f}, with ratio {np.corrcoef(regs[e][k], r[k])[0, 1]:+.2f}): transit term {A[0]:+.1f} +- {A[1]:.1f}, rms {A[2]:.1f}, coef {A[3][0]:+.1f} ppm/sigma")
A = fitA(list(regs))
print(f"  + all: transit term {A[0]:+.1f} +- {A[1]:.1f}, rms {A[2]:.1f}")
print("  ycen OOT-in (pix):", f"{ycen[trs < 0.01].mean() - ycen[trs > 0.99].mean():+.4f}", " ywid OOT-in:", f"{ywid[trs < 0.01].mean() - ywid[trs > 0.99].mean():+.4f}")
b = np.array_split(np.arange(n), 19)
print("  ratio paper/E in 8-int bins (ppm):", " ".join(f"{(r[i].mean() - 1) * 1e6:+.0f}" for i in b))
print("  transit shape in same bins (x100):", " ".join(f"{trs[i].mean() * 100:.0f}" for i in b))
