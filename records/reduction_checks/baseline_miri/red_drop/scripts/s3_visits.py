"""Depths past 10 um from our own Stage 3 spectra of the three in-house MIRI LRS visits, one fit setup.

Writes logs/s3_visits.csv (bin depths, B_ap/F per bin) and prints the 9-10 / 10-11 / 11-12 um contrasts.
"""

import glob
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lcfit import PAPER, VISITS, Fitter  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "logs"
edges = np.arange(5.0, 12.51, 0.25)
rows = []
for key, v in VISITS.items():
    fn = glob.glob(f"{PAPER}/data/inhouse_reductions/{v['target']}/mirimage/Stage3/*/ap5_bg11/*SpecData.h5")[0]
    with h5py.File(fn, "r") as f:
        op = f["optspec"][:].astype(float)
        mk = f["optmask"][:].astype(bool)
        sk = f["skylev"][:].astype(float)
        w = f["wave_1d"][:].astype(float)
        t = f["time"][:].astype(float)
        hw = int(f.attrs["spec_hw"])
    op[mk] = np.nan
    fit = Fitter(t, key)
    # fill masked pixels by the row's time-median times the white series, so a bin sum is not biased by a hole
    white = np.nansum(op[:, (w > 5) & (w < 10)], 1)
    white /= np.nanmedian(white)
    fill = np.nanmedian(op, 0)[None, :] * white[:, None]
    opf = np.where(np.isfinite(op), op, fill)
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = (w >= lo) & (w < hi)
        if s.sum() == 0:
            continue
        lc = opf[:, s].sum(1)
        d, e, rms = fit.fit(lc)
        bf = np.nanmedian(sk[:, s].sum(1) * (2 * hw + 1)) / np.nanmedian(lc)
        nmask = mk[:, s].mean()
        rows.append((key, lo, hi, int(s.sum()), d, e, rms, bf, nmask))
        print(
            f"{key} {lo:6.2f}-{hi:5.2f} nrow {s.sum():2d} depth {d:8.0f} +- {e:5.0f}  rms {rms:6.0f}  B/F {bf:6.2f}  "
            f"masked {nmask:.3f}",
            flush=True,
        )

with open(f"{OUT}/s3_visits.csv", "w") as fo:
    fo.write("visit,wlo,whi,nrows,depth_ppm,err_ppm,rms_ppm,B_ap_over_F,masked_frac\n")
    for r in rows:
        fo.write(",".join(str(x) if isinstance(x, (str, int)) else f"{x:.5g}" for x in r) + "\n")

print("\ncontrasts (inverse-variance means; diagonal errors)")
arr = {k: [r for r in rows if r[0] == k] for k in VISITS}
for k, rr in arr.items():

    def wm(lo, hi):
        """Inverse-variance mean depth, its error and the mean B/F of the bins inside [lo, hi]."""
        sel = [r for r in rr if r[1] >= lo - 1e-9 and r[2] <= hi + 1e-9]
        d = np.array([r[4] for r in sel])
        e = np.array([r[5] for r in sel])
        ww = 1 / e**2
        return (d * ww).sum() / ww.sum(), ww.sum() ** -0.5, np.mean([r[7] for r in sel])

    m57, e57, b57 = wm(5, 7.5)
    m910, e910, b910 = wm(9, 10)
    m1011, e1011, b1011 = wm(10, 11)
    m1112, e1112, b1112 = wm(11, 12)
    print(
        f"{k}: 5-7.5 {m57:.0f}+-{e57:.0f}; 9-10 {m910:.0f}+-{e910:.0f} (B/F {b910:.2f}); 10-11 "
        f"{m1011:.0f}+-{e1011:.0f} (B/F {b1011:.2f}); "
        f"11-12 {m1112:.0f}+-{e1112:.0f} (B/F {b1112:.2f})"
    )
    print(
        f"   10-11 minus 9-10: {m1011 - m910:.0f} +- {np.hypot(e1011, e910):.0f} ppm = "
        f"{(m1011 - m910) / m910 * 100:.2f} % of depth;"
        f"  11-12 minus 9-10: {m1112 - m910:.0f} +- {np.hypot(e1112, e910):.0f}"
    )
