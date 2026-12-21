"""T4b: additive-offset (dilution) test.  Per row block, per column c (11 columns either side of the trace), the mean background-subtracted slope M_c and the
transit amplitude beta_c = star flux of the time-variable part (regression of the column series on the transit shape, plus line + ramp baseline).
If the column flux is star + a uniform offset E, then beta_c = alpha*(M_c - E): E is the intercept; alpha = D_true/D_ref.  E_ap/F = 11 E / (sum_ap M - 11 E).
usage: t4_E.py VISIT CUBE.npy"""
import sys; sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item1")
import h5py, numpy as np
from lcfit5 import *
key, cube = sys.argv[1], sys.argv[2]
C = np.load(cube).astype(float)               # (nint, 270 rows, 72)  rows 130..399
import astropy.io.fits as _fits, os
if os.environ.get("FLAT"):
    _fl = _fits.getdata("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_flat_0789.fits", "SCI").astype(float)[130:400, :]
    _fl = np.where(np.isfinite(_fl) & (_fl > 0.5), _fl, 1.0)
    C = C / _fl[None, :, :]
    print("flat-fielded with jwst_miri_flat_0789")
rows = np.arange(130, 400)
with h5py.File(s3file(key), "r") as f:
    t = f["time"][:].astype(float); x = f["x"][:]; w = f["wave_1d"][:].astype(float)
wmap = dict(zip(x, w)); wav = np.array([wmap.get(r, np.nan) for r in rows])
fit = Fitter(t, key); o = fit.o
BG = np.r_[11:25, 48:61]
bgm = C[:, :, BG].mean(-1)                    # (nint, rows)
S = C - bgm[:, :, None]                       # bg-subtracted slopes
S = S[fit.keep]
T = fit.transit(o["rp"]) - 1.0                # (T-1), negative in transit
A = fit.A                                     # baseline columns (1, t, ramp)
cols = np.arange(25, 48)                      # trace 36 +- 11 -> 25..47
AP = np.arange(31, 42)
def block(r_lo, r_hi):
    sel = (rows >= r_lo) & (rows < r_hi)
    X = S[:, sel][:, :, cols].sum(1)          # (nint, ncol): block-summed column series
    # regress each column series on baseline*(1+ ... ) -> design: [A (baseline), T * Mbar]  with transit amplitude beta linear
    # series = base(t) * (1) + beta*(T);  (baseline*transit cross-term neglected: first order)
    D = np.hstack([A, T[:, None]])
    coef, res, *_ = np.linalg.lstsq(D, X, rcond=None)
    resid = X - D @ coef
    # robust clip once
    sd = 1.4826 * np.median(np.abs(resid - np.median(resid, 0)), 0)
    ok = (np.abs(resid) < 5 * sd[None, :])
    beta = np.zeros(len(cols)); ebeta = np.zeros(len(cols)); M = np.zeros(len(cols))
    for j in range(len(cols)):
        m = ok[:, j]; cj, *_ = np.linalg.lstsq(D[m], X[m, j], rcond=None); r = X[m, j] - D[m] @ cj
        cov = np.linalg.inv(D[m].T @ D[m]) * r.var(ddof=D.shape[1])
        beta[j] = cj[-1]; ebeta[j] = np.sqrt(cov[-1, -1]); M[j] = X[m, j].mean()
    # beta = alpha*(M - E)  ->  weighted LSQ of beta on M
    Wt = 1 / ebeta**2
    Dm = np.vstack([M, np.ones_like(M)]).T
    cov = np.linalg.inv(Dm.T @ (Dm * Wt[:, None])); p = cov @ (Dm.T @ (Wt * beta))
    chi2 = (Wt * (beta - Dm @ p)**2).sum()
    alpha, icpt = p; E = -icpt / alpha
    # error on E by propagation (alpha, icpt correlated)
    g = np.array([icpt / alpha**2, -1 / alpha]); eE = np.sqrt(g @ cov @ g)
    cap = np.isin(cols, AP)
    F = M[cap].sum() - cap.sum() * E
    return alpha, E, eE, cap.sum() * E / F, cap.sum() * eE / F, chi2 / (len(cols) - 2), wav[sel].mean(), M[cap].sum()
print(f"{key}: E = uniform per-pixel offset in the +-11 column gap (relative to the +-11..bg columns), block sums over rows; E_ap/F = 11*E over the star flux in the aperture")
print(" um      rows        alpha(D/Dref)  E(DN/group/row)  E_ap/F(%)  chi2/dof")
res = []
for r_hi in range(392, 140, -20):
    r_lo = r_hi - 20
    a, E, eE, f, ef, chi, wl, Map = block(r_lo, r_hi)
    res.append((wl, a, E, eE, f * 100, ef * 100, chi))
    print(f"{wl:6.2f}  {r_lo}-{r_hi}  {a:8.3f}   {E:9.3f}+-{eE:6.3f}   {f*100:7.2f}+-{ef*100:5.2f}   {chi:5.2f}")
res = np.array(res)
for lo, hi in ((5, 9), (9, 10), (10, 11), (11, 12)):
    m = (res[:, 0] >= lo) & (res[:, 0] < hi)
    if m.sum():
        wgt = 1 / res[m, 5]**2
        print(f"{lo}-{hi} um: weighted mean E_ap/F = {np.sum(wgt*res[m,4])/wgt.sum():+.2f} +- {wgt.sum()**-.5:.2f} % (n blocks {m.sum()}, alpha mean {res[m,1].mean():.3f})")
