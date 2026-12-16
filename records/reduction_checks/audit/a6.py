"""Measure the pixel-level noise in the Stage 3 spectra before ingress, per quarter of the detector.

Compares the scatter of the residuals about a linear trend with the photon noise and the quoted error, and reports the
residual correlation between neighbouring pixels.
"""

import numpy as np, glob
import astraeus.xarrayIO as xrio

R = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b/"
for det in ["nrs1", "nrs2"]:
    s = xrio.readXR(glob.glob(R + det + "/Stage3/*/ap*/S3_*_SpecData.h5")[0])
    spec = s.optspec.values
    err = s.opterr.values
    om = s.optmask.values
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
    sc = np.std(res, 0)
    N = np.median(sub, 0)
    e = np.median(esub, 0)
    for lo, hi in [(0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0)]:
        i = slice(int(lo * len(N)), int(hi * len(N)))
        print(
            det,
            "quarter",
            lo,
            "flux e-/int median",
            np.median(N[i]).round(0),
            "opterr/sqrt(N)",
            np.median(e[i] / np.sqrt(N[i])).round(3),
            "scatter/sqrt(N)",
            np.median(sc[i] / np.sqrt(N[i])).round(3),
            "scatter/opterr",
            np.median(sc[i] / e[i]).round(3),
        )
    # adjacent-pixel correlation of residuals
    r = res / sc
    cc = [np.mean(r[:, j] * r[:, j + 1]) for j in range(r.shape[1] - 1)]
    print(
        det,
        " adjacent-pixel residual correlation median",
        np.median(cc).round(3),
        " next-adjacent",
        np.median([np.mean(r[:, j] * r[:, j + 2]) for j in range(r.shape[1] - 2)]).round(3),
    )
    # common-mode: correlation of each pixel with white-light residual
    w = r.mean(1)
    print(
        det,
        " std of mean residual over pixels vs expected 1/sqrt(Npix):",
        np.std(w).round(3),
        (1 / np.sqrt(r.shape[1])).round(3),
    )
