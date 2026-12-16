"""Compare the published spectrum bins with ours and measure the pixel-level scatter of the Stage 3 spectra.

Checks that the bin edges match, how many pixels fall in each bin and how much of it the spectrum covers, then fits a
line to each pixel before ingress and compares the residual scatter with the quoted error.
"""

import numpy as np, glob
import astraeus.xarrayIO as xrio

R = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b/"
P = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_data/raw/zenodo_23244472/transmission_spectra/"
for det in ["nrs1", "nrs2"]:
    mid, wid, dep, err = np.loadtxt(P + f"HAT-P-30b_Eureka_R100_{det}.txt", unpack=True)
    b = np.loadtxt(R + det + "/bins.txt")
    lo, hi = mid - wid / 2, mid + wid / 2
    print(
        det,
        "nbins",
        len(mid),
        "max |lo-bins|",
        np.abs(lo - b[:, 0]).max(),
        "max|hi-bins|",
        np.abs(hi - b[:, 1]).max(),
        " contiguous gap max",
        np.abs(lo[1:] - hi[:-1]).max(),
        "R=mid/width",
        np.median(mid / wid),
    )
    f = glob.glob(R + det + "/Stage3/*/ap*/S3_*_SpecData.h5")[0]
    s = xrio.readXR(f)
    w = s.wave_1d.values
    x = s.x.values
    print(" S3 cols", x[0], x[-1], "wave", w[0], w[-1], "monotonic", np.all(np.diff(w) > 0) or np.all(np.diff(w) < 0))
    ws = np.sort(w)
    cnt = [((ws >= l) & (ws < h)).sum() for l, h in b]
    print(" pixels/bin first3", cnt[:3], "last3", cnt[-3:], "min", min(cnt), "max", max(cnt))
    cov = [(min(h, ws[-1]) - max(l, ws[0])) / (h - l) for l, h in b]
    print(" bin coverage min", min(cov), "first", cov[0], "last", cov[-1])
    om = s.optmask.values
    print(" optmask: total masked", om.sum(), " n cols fully masked", (om.all(0)).sum(), " n_int", om.shape[0])
    print(" time", s.time.values[0], s.time.values[-1])
    print(" keys", list(s.data_vars))
    spec = s.optspec.values
    err = s.opterr.values
    tm = s.time.values - 60380.0
    oot = tm < 0.139 - 0.06
    ok = np.logical_not(om[oot]).all(0) & np.isfinite(spec[oot]).all(0)
    sub = spec[oot][:, ok]
    esub = err[oot][:, ok]
    tt = tm[oot]
    res = np.empty_like(sub)
    for j in range(sub.shape[1]):
        c = np.polyfit(tt, sub[:, j], 1)
        res[:, j] = sub[:, j] - np.polyval(c, tt)
    ratio = np.std(res, 0) / np.median(esub, 0)
    print(
        " pre-ingress n int",
        oot.sum(),
        " pixel-level scatter/opterr median",
        np.median(ratio),
        " 16-84",
        np.percentile(ratio, [16, 84]),
        "unit",
        s.optspec.attrs,
    )
