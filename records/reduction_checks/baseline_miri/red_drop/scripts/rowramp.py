"""Per-detector-row signatures of the three in-house MIRI LRS visits (our Stage 3 spectra).

For each row: the early ramp of the star (optspec) and of the background (skylev), as the mean over minutes 2.4-15
after the first integration over the mean over minutes 60-120 (all before first contact), minus 1; and a
fixed-orbit depth. Writes logs/rowramp.csv and prints 0.25 um averages and odd/even-row depths.
"""

import glob
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lcfit import PAPER, VISITS, Fitter  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "logs"
res = []
for key, v in VISITS.items():
    fn = glob.glob(f"{PAPER}/data/inhouse_reductions/{v['target']}/mirimage/Stage3/*/ap5_bg11/*SpecData.h5")[0]
    with h5py.File(fn, "r") as f:
        op = f["optspec"][:].astype(float)
        mk = f["optmask"][:].astype(bool)
        sk = f["skylev"][:].astype(float)
        w = f["wave_1d"][:].astype(float)
        x = f["x"][:]
        t = f["time"][:].astype(float)
    op[mk] = np.nan
    tm = (t - t[0]) * 1440
    early = (tm >= 2.4) & (tm < 15)
    late = (tm >= 60) & (tm < 120)
    fit = Fitter(t, key)
    white = np.nansum(op[:, (w > 5) & (w < 10)], 1)
    white /= np.nanmedian(white)
    for j in range(len(w)):
        s = op[:, j]
        s = np.where(np.isfinite(s), s, np.nanmedian(s) * white)
        b = sk[:, j]
        a_s = np.nanmean(s[early]) / np.nanmean(s[late]) - 1
        a_b = np.nanmean(b[early]) / np.nanmean(b[late]) - 1
        try:
            d, e, _ = fit.fit(s) if w[j] > 7.5 else (np.nan, np.nan, np.nan)
        except Exception:
            d, e = np.nan, np.nan
        res.append((key, int(x[j]), w[j], a_s * 1e6, a_b * 1e6, np.nanmedian(b), np.nanmedian(s), d, e))

with open(f"{OUT}/rowramp.csv", "w") as fo:
    fo.write("visit,row,wave_um,star_ramp_ppm,bkg_ramp_ppm,bkg_per_pix,star_flux,depth_ppm,depth_err_ppm\n")
    for r in res:
        fo.write(f"{r[0]},{r[1]},{r[2]:.4f},{r[3]:.0f},{r[4]:.0f},{r[5]:.4g},{r[6]:.5g},{r[7]:.0f},{r[8]:.0f}\n")

print("0.25 um averages: star ramp (early/late-1, ppm), background ramp (ppm), rows, row-depth mean")
edges = np.arange(7.5, 12.26, 0.25)
for key in VISITS:
    rr = np.array([r[1:] for r in res if r[0] == key], float)
    print(f"== {key}")
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = (rr[:, 1] >= lo) & (rr[:, 1] < hi)
        dd, ee = rr[s, 6], rr[s, 7]
        wgt = 1 / ee**2
        print(
            f"  {lo:5.2f}-{hi:5.2f} rows {int(rr[s, 0].max()):3d}-{int(rr[s, 0].min()):3d}  star ramp "
            f"{np.mean(rr[s, 2]):7.0f}  "
            f"bkg ramp {np.mean(rr[s, 3]):7.0f}  row depths {np.sum(dd * wgt) / np.sum(wgt):7.0f}"
        )
    # odd/even rows past and below 10 um
    for lo, hi in [(8.0, 10.0), (10.0, 12.0)]:
        out = []
        for par in (0, 1):
            s = (rr[:, 1] >= lo) & (rr[:, 1] < hi) & (rr[:, 0] % 2 == par)
            wgt = 1 / rr[s, 7] ** 2
            out.append((np.sum(rr[s, 6] * wgt) / wgt.sum(), wgt.sum() ** -0.5))
        print(
            f"  {lo}-{hi} um even rows {out[0][0]:.0f}+-{out[0][1]:.0f}  odd rows {out[1][0]:.0f}+-{out[1][1]:.0f}  "
            f"odd-even {out[1][0] - out[0][0]:.0f}+-{np.hypot(out[0][1], out[1][1]):.0f}"
        )
