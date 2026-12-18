"""Box extraction from our WASP-39b MIRI LRS Stage 2 images (calints, DN/s): aperture, background and per-column arms.

Every arm shares one fit (lcfit.Fitter: fixed orbit, fixed LD, exponential ramp at the white r1 plus a line), so
differences between arms are measured; absolute levels are not assigned to a setting.
Writes logs/calints_arms.csv.
"""

import glob
import sys
from pathlib import Path

import numpy as np
import astropy.io.fits as fits
from scipy.ndimage import median_filter

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lcfit import PAPER, Fitter  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "logs"
S2 = glob.glob(f"{PAPER}/data/inhouse_reductions/WASP-39b_MIRI_LRS/mirimage/Stage2/S2_*")[0]
R0, R1 = 140, 330  # detector rows kept (about 12.0 to 7.6 um)
C0, C1 = 11, 61  # columns kept (the extraction window of the baseline)
files = sorted(glob.glob(f"{S2}/*calints.fits"))
sci, dq, tt = [], [], []
for fn in files:
    with fits.open(fn) as f:
        sci.append(f["SCI"].data[:, R0:R1, C0:C1].astype(np.float64))
        dq.append(f["DQ"].data[:, R0:R1, C0:C1])
        tt.append(f["INT_TIMES"].data["int_mid_BJD_TDB"])
        wave = f["WAVELENGTH"].data[R0:R1, C0:C1]
sci = np.concatenate(sci)
dq = np.concatenate(dq)
t = np.concatenate(tt)
nint = len(t)
bad = (dq & 1).astype(bool) | ~np.isfinite(sci)
print("integrations", nint, "flagged fraction", bad.mean())
# temporal cleaning: flagged pixels and 5-sigma outliers against a 21-integration running median
med = median_filter(np.where(bad, np.nanmedian(sci, 0)[None], sci), size=(21, 1, 1), mode="nearest")
resid = sci - med
mad = 1.4826 * np.median(np.abs(resid), axis=0)
out = bad | (np.abs(resid) > 5 * mad[None])
print("replaced fraction", out.mean())
sci = np.where(out, med, sci)
dead = ~np.isfinite(sci).all(axis=0)
print(
    "pixels with no good value",
    int(dead.sum()),
    "at (row, col)",
    [(int(a) + R0, int(b) + C0) for a, b in zip(*np.where(dead))][:10],
)
# a pixel never good: mean of its two row neighbours (columns c-1, c+1)
for a, b in zip(*np.where(dead)):
    nb = [sci[:, a, c] for c in (b - 1, b + 1) if 0 <= c < sci.shape[2] and not dead[a, c]]
    sci[:, a, b] = np.mean(nb, axis=0)

mframe = np.median(sci, 0)
cols = np.arange(C0, C1)
# trace centre per row from the median frame: centroid of the 7 brightest columns after a column-median floor
cen = []
for j in range(R1 - R0):
    prof = mframe[j] - np.median(mframe[j])
    k = np.argmax(prof)
    s = slice(max(k - 3, 0), k + 4)
    cen.append(np.sum(prof[s] * cols[s]) / np.sum(prof[s]))
cen = np.array(cen)
xc = int(np.round(np.median(cen)))
print("trace column (median over rows)", xc, "range", cen.min().round(2), cen.max().round(2))
wl = wave[:, xc - C0]
rows = np.arange(R0, R1)

bands = {
    "9-10": (9.0, 10.0),
    "10-11": (10.0, 11.0),
    "11-12": (11.0, 12.0),
    "10.0-10.5": (10.0, 10.5),
    "10.5-11.0": (10.5, 11.0),
    "8-9": (8.0, 9.0),
}
fit = Fitter(t, "W39")


def bkg(img, which):
    """Per-row background per pixel, shape (nint, nrow). img: (nint, nrow, ncol)."""
    d = np.abs(cols - xc)
    if which == "std":  # Eureka bg_hw 11 with mean: columns further than 11 from the trace
        m = d > 11
    elif which == "near":
        m = (d >= 7) & (d <= 11)
    elif which == "far":
        m = d >= 17
    elif which == "left":
        m = (d > 11) & (cols < xc)
    elif which == "right":
        m = (d > 11) & (cols > xc)
    elif which in ("lin", "quad"):
        m = d > 11
        deg = 1 if which == "lin" else 2
        x = cols[m] - xc
        V = np.vander(x, deg + 1)
        coef = np.einsum("pk,ijk->ijp", np.linalg.pinv(V), img[:, :, m])
        return coef[:, :, -1]  # the polynomial at the trace column
    elif which == "none":
        return np.zeros(img.shape[:2])
    return np.median(img[:, :, m], axis=2) if which.endswith("med") else img[:, :, m].mean(axis=2)


results = []


def run(label, band, bgw, hw):
    """Fit one arm (band, background method, aperture half-width), record it and return depth, error and B/F."""
    lo, hi = bands[band]
    rs = (wl >= lo) & (wl < hi)
    img = sci[:, rs, :]
    b = bkg(img, bgw)
    ap = np.abs(cols - xc) <= hw
    lc = (img[:, :, ap] - b[:, :, None]).sum(axis=(1, 2))
    d, e, rms = fit.fit(lc)
    fl = np.median(lc)
    bf = np.median(b.sum(1)) * ap.sum() / fl
    results.append((label, band, bgw, hw, d, e, bf))
    return d, e, bf


print("\nA. aperture half-width (std background)")
for band in ["8-9", "9-10", "10-11", "11-12"]:
    line = []
    for hw in [1, 2, 3, 4, 5, 6, 8]:
        d, e, bf = run("aperture", band, "std", hw)
        line.append(f"hw{hw} {d:6.0f}+-{e:3.0f} (B/F {bf:4.1f})")
    print(f"  {band:6s} " + "  ".join(line), flush=True)

print("\nB. background region / method (hw 5)")
for band in ["8-9", "9-10", "10-11", "11-12", "10.0-10.5", "10.5-11.0"]:
    line = []
    for bgw in ["std", "near", "far", "left", "right", "lin", "quad", "none"]:
        d, e, bf = run("background", band, bgw, 5)
        line.append(f"{bgw} {d:6.0f}")
    print(f"  {band:9s} " + "  ".join(line), flush=True)

print("\nC. per-column depth (std background): depth_c = d0 * S_c / (S_c + eps), eps in units of the background")
for band in ["8-9", "9-10", "10-11", "11-12"]:
    lo, hi = bands[band]
    rs = (wl >= lo) & (wl < hi)
    img = sci[:, rs, :]
    b = bkg(img, "std")
    btot = np.median(b.sum(1))
    dd, ee, ss = [], [], []
    for c in range(xc - 5, xc + 6):
        lc = (img[:, :, c - C0] - b).sum(1)
        d, e, _ = fit.fit(lc)
        dd.append(d)
        ee.append(e)
        ss.append(np.median(lc))
        results.append(("column", band, "std", c - xc, d, e, btot / np.median(lc)))
    dd, ee, ss = map(np.array, (dd, ee, ss))
    # grid fit over eps (as a fraction of the per-pixel background), d0 linear
    best = None
    for epsf in np.linspace(-0.05, 0.05, 2001):
        eps = epsf * btot
        g = ss / (ss + eps)
        if np.any(ss + eps <= 0):
            continue
        wgt = 1 / ee**2
        d0 = np.sum(wgt * g * dd) / np.sum(wgt * g * g)
        chi = np.sum(wgt * (dd - d0 * g) ** 2)
        if best is None or chi < best[0]:
            best = (chi, epsf, d0)
    chis = []
    for epsf in np.linspace(-0.05, 0.05, 2001):
        eps = epsf * btot
        if np.any(ss + eps <= 0):
            chis.append(np.inf)
            continue
        g = ss / (ss + eps)
        wgt = 1 / ee**2
        d0 = np.sum(wgt * g * dd) / np.sum(wgt * g * g)
        chis.append(np.sum(wgt * (dd - d0 * g) ** 2))
    chis = np.array(chis)
    grid = np.linspace(-0.05, 0.05, 2001)
    ok = grid[chis <= best[0] + 1]
    ok = ok if ok.size else np.array([np.nan])
    flat = np.sum(dd / ee**2) / np.sum(1 / ee**2)
    chi_flat = np.sum((dd - flat) ** 2 / ee**2)
    print(f"  {band:6s} column depths: " + " ".join(f"{d:.0f}" for d in dd))
    print(
        f"         S_c/S_peak: "
        + " ".join(f"{s / ss.max():.2f}" for s in ss)
        + f"  (B_per_pix x 11 / S_ap = {btot * 11 / ss.sum():.2f})"
    )
    print(
        f"         flat: {flat:.0f}, chi2 {chi_flat:.1f}/10;  best eps {best[1] * 100:+.2f}% of B_pix (1-sigma "
        f"{ok.min() * 100:+.2f} to {ok.max() * 100:+.2f}),"
        f" d0 {best[2]:.0f}, chi2 {best[0]:.1f}/9",
        flush=True,
    )

with open(f"{OUT}/calints_arms.csv", "w") as fo:
    fo.write("arm,band,background,hw_or_col,depth_ppm,err_ppm,B_over_F\n")
    for r in results:
        fo.write(f"{r[0]},{r[1]},{r[2]},{r[3]},{r[4]:.1f},{r[5]:.1f},{r[6]:.4f}\n")
