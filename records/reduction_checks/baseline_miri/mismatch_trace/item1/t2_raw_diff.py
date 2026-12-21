"""T2b: paired differences of the raw-ramp extraction against the Stage 3 standard spectrum, and window against window, with errors from the
DIFFERENCE light curves (depth of y_a(t) - y_b(t), each normalised by its own median, same fixed-orbit fit as t1), so shared photon noise cancels.
Contrast = inverse-variance mean (weights of the Stage 3 spectrum) of 0.25 um bins in a band minus that of 9-10 um; errors add the per-bin
difference errors in quadrature (bins are independent rows).  usage: t2_raw_diff.py W39 raw_w39.npz"""
import sys

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item1")
import h5py
import numpy as np
from lcfit5 import *

key, npz = sys.argv[1], sys.argv[2]
z = np.load(npz)
star = z["star"].astype(float)
names = list(z["names"])
rows = z["rows"]
with h5py.File(s3file(key), "r") as f:
    x = f["x"][:]
    w = f["wave_1d"][:].astype(float)
    t = f["time"][:].astype(float)
    std = f["stdspec"][:].astype(float)
    mk = f["optmask"][:].astype(bool)
wrow = dict(zip(x, w))
wav = np.array([wrow.get(r, np.nan) for r in rows])
std[mk] = np.nan
fit = Fitter(t, key)
edges = np.arange(5.0, 12.01, 0.25)
cen = 0.5 * (edges[:-1] + edges[1:])


def binlc(arr, wv, lo, hi):
    s = (wv >= lo) & (wv < hi)
    lc = np.nansum(arr[:, s], 1)
    lc = np.where(np.isfinite(lc), lc, np.nan)
    return lc / np.nanmedian(lc)


def depth_of(y):
    d, e, _ = fit.fit(np.asarray(y, float))
    return d, e


def paired(a_name, b_name):
    """per-bin depth(a) - depth(b) and its error from the difference series."""
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        ya = binlc(std if a_name == "std" else star[:, names.index(a_name), :], w if a_name == "std" else wav, lo, hi)
        yb = binlc(std if b_name == "std" else star[:, names.index(b_name), :], w if b_name == "std" else wav, lo, hi)
        # difference series, re-centred on 1 so the fitter normalises it sensibly
        dy = 1.0 + (ya - yb)
        d, e = depth_of(dy)  # depth of (ya - yb) is d - (the offset of the unit series): fit returns rp^2 of 1+dy-> use difference of depths instead
        out.append((depth_of(ya)[0] - depth_of(yb)[0], e, depth_of(yb)))
    return out


# the error of depth_a - depth_b: fit the unit-offset difference series, whose fitted "depth" is a depth difference in the same linear regime
def contrast(vals_d, vals_e, wts, lo, hi, ref_lo=9.0, ref_hi=10.0):
    def band(l, h):
        m = (cen >= l) & (cen < h) & np.isfinite(vals_d)
        ww = 1 / wts[m] ** 2
        ww = ww / ww.sum()
        return (ww * vals_d[m]).sum(), np.sqrt((ww**2 * vals_e[m] ** 2).sum())

    a, ea = band(lo, hi)
    b, eb = band(ref_lo, ref_hi)
    return a - b, np.hypot(ea, eb)


# weights: errors of the Stage 3 depths
base = [depth_of(binlc(std, w, lo, hi)) for lo, hi in zip(edges[:-1], edges[1:])]
wts = np.array([b[1] for b in base])
std_depth = np.array([b[0] for b in base])
print(f"{key}: contrast in ppm of band minus 9-10 um; first row: Stage 3 standard spectrum (white-noise error); other rows: DIFFERENCE from it")
print(f"{'extraction':16s} {'10-10.5 minus 9-10':>22s} {'10-11 minus 9-10':>22s} {'11-12 minus 9-10':>22s}")
cs = []
for lo, hi in ((10, 10.5), (10, 11), (11, 12)):
    pass
d0 = std_depth
e0 = wts
print(f"{'stage3_stdspec':16s} " + " ".join(f"{contrast(d0, e0, wts, lo, hi)[0]:+10.0f}+-{contrast(d0, e0, wts, lo, hi)[1]:5.0f}" for lo, hi in ((10, 10.5), (10, 11), (11, 12))))
for n in names:
    res = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        ya = binlc(star[:, names.index(n), :], wav, lo, hi)
        yb = binlc(std, w, lo, hi)
        d_a = depth_of(ya)[0]
        d_b = depth_of(yb)[0]
        # error of the difference: fit the difference series scaled so that it is a depth (ya - yb is ~ 1e-3); use the linear amplitude of the transit
        # template in (ya - yb) with the same baseline: depth ~ 2 rp * d(rp) -> use the fitter on 1 - (ya - yb) * k? simpler: bootstrap
        res.append((d_a - d_b, ya, yb))
    dd = np.array([r[0] for r in res])
    # bootstrap over time blocks (blocks of 20 integrations) of the pair of series: resample blocks, refit both, take difference of contrasts
    rng = np.random.default_rng(1)
    nb = 120
    blk = 20
    nint = star.shape[0]
    bs = []
    for _ in range(nb):
        starts = rng.integers(0, nint - blk, size=nint // blk)
        idx = np.concatenate([np.arange(s, s + blk) for s in starts])
        bs.append(idx)
    # contrasts for each bootstrap resample
    vals = []
    for idx in bs[:nb]:
        # refit with the same fitter geometry but on resampled data is not valid (time order matters); instead jackknife-by-block delete-d on residual differences
        break
    # block-jackknife of the contrast difference: delete one contiguous block of the visit at a time (20 blocks), refit with the points removed (masked as NaN)
    nblk = 20
    edges_t = np.linspace(0, nint, nblk + 1).astype(int)
    jk = []
    for j in range(nblk):
        keep = np.ones(nint, bool)
        keep[edges_t[j]:edges_t[j + 1]] = False
        da = []
        db = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            ya = binlc(star[:, names.index(n), :], wav, lo, hi).copy()
            yb = binlc(std, w, lo, hi).copy()
            ya[~keep] = np.nan
            yb[~keep] = np.nan
            da.append(depth_of(ya)[0])
            db.append(depth_of(yb)[0])
        jk.append((np.array(da), np.array(db)))
    out = []
    for lo, hi in ((10, 10.5), (10, 11), (11, 12)):
        def c(dv):
            return contrast(dv, np.zeros_like(dv), wts, lo, hi)[0]
        full = c(dd)
        vs = np.array([c(a - b) for a, b in jk])
        # delete-one-block jackknife variance
        var = (nblk - 1) / nblk * ((vs - vs.mean()) ** 2).sum()
        out.append((full, np.sqrt(var)))
    print(f"{n:16s} " + " ".join(f"{a:+10.0f}+-{b:5.0f}" for a, b in out))
