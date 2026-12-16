"""Run Eureka's own median-frame cleaning on one Stage 2 file and report what it flags.

Usage: median_clean_test.py CALINTS_FITS X0 X1

Builds the median flux and error frames as Eureka's Stage 3 does (DO_NOT_USE pixels masked), calls
`optspex.get_clean` at two thresholds, and counts the pixels each call changed, with the state of every row.
"""

import sys
import types

import numpy as np
import scipy.ndimage as spn
from astropy.io import fits
from eureka.S3_data_reduction import optspex

path, x0, x1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
with fits.open(path) as hdul:
    flux = hdul["SCI"].data[:, :, x0:x1].astype(float)
    err = hdul["ERR"].data[:, :, x0:x1].astype(float)
    dq = hdul["DQ"].data[:, :, x0:x1]
mask = (dq % 2 == 1) | np.logical_not(np.isfinite(flux)) | np.logical_not(np.isfinite(err))
medflux = np.ma.median(np.ma.masked_where(mask, flux), axis=0)
mederr = np.ma.median(np.ma.masked_where(mask, err), axis=0)
ny, nx = medflux.shape
data = types.SimpleNamespace(x=np.arange(nx), y=np.arange(ny))
print(
    f"frame {ny} x {nx}; masked in the median {int(np.ma.getmaskarray(medflux).sum())}; "
    f"median error: zeros {int(np.sum(mederr.filled(1) == 0))}, non-finite data under the mask "
    f"{int(np.sum(np.logical_not(np.isfinite(mederr.data))))}"
)
smooth_err = spn.median_filter(mederr, size=(1, 13))
print(
    f"smoothed error as Eureka computes it: type {type(smooth_err).__name__}, "
    f"zeros {int(np.sum(np.asarray(smooth_err) == 0))}, "
    f"non-finite {int(np.sum(np.logical_not(np.isfinite(np.asarray(smooth_err)))))}"
)
eureka_clip = optspex.sigma_clip


def nan_aware_clip(residuals, **kwargs):
    """The same clip with astropy's named, NaN-aware statistics: a masked pixel no longer disables its whole row."""
    kwargs.update(cenfunc="median", stdfunc="std")
    return eureka_clip(residuals, **kwargs)


for thresh, clip in ((5, eureka_clip), (3, eureka_clip), (5, nan_aware_clip), (3, nan_aware_clip)):
    optspex.sigma_clip = clip
    print("as Eureka calls it:" if clip is eureka_clip else "NaN-aware statistics:")
    meta = types.SimpleNamespace(window_len=13, median_thresh=thresh)
    clean = optspex.get_clean(data, meta, None, medflux, mederr)
    changed = (clean != medflux.filled(np.nan)) & np.logical_not(np.ma.getmaskarray(medflux))
    print(
        f"median_thresh {thresh}: {int(changed.sum())} unmasked pixels changed; per row: {changed.sum(axis=1).tolist()}"
    )
    resid = (clean - spn.median_filter(clean, size=(1, 13))) / np.asarray(smooth_err)
    print(f"   strong outliers left (|resid| > 30) per row: {[int(np.sum(np.abs(r) > 30)) for r in resid]}")
    ys, xs = np.nonzero(changed)
    big = np.argsort(-np.abs((clean - medflux.filled(np.nan))[ys, xs]))[:8]
    print(
        "   largest changes (x, y, before, after):",
        [(int(xs[k]) + x0, int(ys[k]), int(medflux[ys[k], xs[k]]), int(clean[ys[k], xs[k]])) for k in big],
    )
    print(f"   rows with a masked pixel: {int(np.ma.getmaskarray(medflux).any(axis=1).sum())} of {ny}")
