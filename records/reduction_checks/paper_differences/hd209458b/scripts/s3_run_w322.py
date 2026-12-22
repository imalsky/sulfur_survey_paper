"""s3_run.py with an inverse-variance weighted-average background (review point D).

Maguire et al. 2026 state a "weighted average column-by-column background" (maguire26_hd209.txt:177-179). Eureka!
1.4 (and 1.2.1, background.py:239) fits bg_deg 0 with an unweighted np.polyfit. This wrapper replaces, for
bg_deg 0 only, the per-column fit by the mean weighted by 1/err^2 of the same pixels, with Eureka!'s own outlier
loop (same threshold and bg_method rule). Everything else is s3_run.py.
usage: s3_run_w.py LABEL CALDIR NCPU [KEY=VALUE ...]   (needs bg_deg=0)
"""
import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item2/scripts")
import s3_run322 as s3_run  # noqa: E402
from eureka.S3_data_reduction import background, nircam  # noqa: E402

ERR = {}
_orig_bgsub = background.BGsubtraction


def bgsub(data, meta, log, m, isplots=0, group=None):
    assert meta.bg_deg == 0 and meta.bg_dir == "CxC", "weighted average needs bg_deg 0, CxC"
    ERR["err"] = data.err.values  # inherited by the fork pool created inside BGsubtraction
    return _orig_bgsub(data, meta, log, m, isplots, group)


def fitbg_w(dataim, err, meta, mask, x1, x2, threshold):
    """Columns are rows after the transpose (isrotate 2), as in background.fitbg."""
    dataim, err, mask = dataim.T, err.T, mask.T.copy()
    ny, nx = dataim.shape
    bg = np.zeros((ny, nx))
    xvals_all = np.arange(nx)
    for j in range(ny):
        xvals = np.concatenate((xvals_all[: x1], xvals_all[x2 + 1:]))
        while True:
            good = xvals[~mask[j, xvals]]
            if len(good) == 0:
                break
            d, w = dataim[j, good], 1.0 / err[j, good] ** 2
            ok = np.isfinite(w) & (w > 0)
            mu = np.sum(w[ok] * d[ok]) / np.sum(w[ok]) if ok.any() else np.mean(d)
            res = d - mu
            if meta.bg_method == "median":
                sd = np.median(np.abs(np.ediff1d(res)))
            elif meta.bg_method == "mean":
                sd = np.mean(np.abs(np.ediff1d(res)))
            else:
                sd = np.std(res)
            if sd == 0:
                sd = np.inf
            st = np.abs(res) / sd
            loc = np.argmax(st)
            if st[loc] > threshold:
                mask[j, good[loc]] = True
            else:
                break
        if len(good):
            bg[j] = mu
    return bg.T, mask.T


def fit_bg(dataim, datamask, n, meta, isplots=0):
    bg, mask = fitbg_w(dataim, ERR["err"][n], meta, datamask, int(meta.bg_y1), int(meta.bg_y2), meta.p3thresh)
    return bg, mask, n


background.BGsubtraction = bgsub
nircam.fit_bg = fit_bg

if __name__ == "__main__":
    assert any(a == "bg_deg=0" for a in sys.argv[4:]), "pass bg_deg=0"
    s3_run.main()
