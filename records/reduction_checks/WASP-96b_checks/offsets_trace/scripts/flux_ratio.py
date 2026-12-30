"""Out-of-transit flux ratio ours/theirs per column against 1/flux, and our own extraction and background checks.

If their extracted flux carried an extra time-constant term b per column (or ours lacked one), the ratio
ours/theirs would be k (1 - b / F) and the depth difference b / F times the depth. Fits ratio = k0 + k1 / F per
detector and reports the implied depth change at the median flux. Also the model-free proxy depth (columns.py)
of our box spectrum (stdspec) against our optimal one, and of the NRS2 Stage 3 run with background beyond 10 pixels
against the one beyond 8.

The first argument is the folder where the Zenodo archive is unpacked (unzip of
records/published_spectra/raw/zenodo_17065171/WASP-96b_Zenodo.zip); it holds WASP-96b_Zenodo/.

usage: flux_ratio.py ZEN_PARENT
"""

import glob
import sys
from pathlib import Path

import h5py
import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent))
from columns import RED, ZEN, contact_phases, proxy  # noqa: E402


def load(path, key):
    """Read the time, wavelength and the key spectrum cube from a Stage 3 SpecData file, masked points as NaN."""
    f = h5py.File(path)
    fl = f[key][:].astype("<f8")
    fl[f["optmask"][:].astype(bool)] = np.nan
    return f["time"][:].astype("<f8"), f["wave_1d"][:].astype("<f8"), fl


for det in ("nrs1", "nrs2"):
    s3 = glob.glob(f"{RED}/{det}/Stage3/S3_2026-12-16_*/ap4_bg8/*SpecData.h5")[0]
    t, w, opt = load(s3, "optspec")
    _, _, std = load(s3, "stdspec")
    out, inn, _ = contact_phases(t)
    h = fits.open(f"{ZEN}/Light_Curves/WASP-96_{det}_box_spectra_fullres.fits")
    w_t, fl_t = h[1].data.astype("<f8"), h[3].data.astype("<f8")
    j = np.argmin(np.abs(w[:, None] - np.where(np.isfinite(w_t), w_t, np.inf)[None, :]), axis=1)
    F = np.nanmedian(opt[out], axis=0)
    Ft = np.nanmedian(fl_t[out], axis=0)[j]
    r = F / Ft
    ok = np.isfinite(r) & (np.abs(w - w_t[j]) < 2e-4) & (F > 0)
    med = np.median(r[ok])
    ok &= np.abs(r / med - 1) < 0.05
    X = np.vstack([np.ones(ok.sum()), 1 / F[ok]]).T
    c, *_ = np.linalg.lstsq(X, r[ok], rcond=None)
    res = r[ok] - X @ c
    cov = np.linalg.inv(X.T @ X) * np.var(res)
    b = -c[1] / c[0]  # ratio = k (1 - b / F)
    Fm = np.median(F[ok])
    print(
        f"{det}: ratio ours/theirs median {med:.3f}, scatter {np.std(res) / c[0] * 100:.2f} %; fit k {c[0]:.3f}, "
        f"b {b:+.0f} +- {np.sqrt(cov[1, 1]) / c[0]:.0f} e- per column per integration; b/F at median F ({Fm:.0f}) "
        f"{b / Fm * 100:+.3f} %, i.e. {b / Fm * 14150:+.0f} ppm of depth"
    )
    for lo_, hi_ in np.percentile(F[ok], [[0, 25], [25, 50], [50, 75], [75, 100]]):
        s = ok & (F >= lo_) & (F <= hi_)
        print(f"    flux {lo_:7.0f}-{hi_:7.0f}: ratio/k {np.median(r[s]) / c[0]:.5f}")
    d_opt, d_std = proxy(t, opt), proxy(t, std)
    g = np.isfinite(d_opt) & np.isfinite(d_std)
    dd = (d_std - d_opt)[g] * 1e6
    print(
        f"  our box (stdspec) - our optimal: mean {dd.mean():+.1f} +- {dd.std() / np.sqrt(g.sum()):.1f} ppm over "
        f"{g.sum()} columns"
    )
    if det == "nrs2":
        old = glob.glob(f"{RED}/{det}/Stage3/S3_2026-12-13_*/ap4_bg10/*SpecData.h5")[0]
        t10, w10, o10 = load(old, "optspec")
        d10 = proxy(t10, o10)
        k = np.argmin(np.abs(w[:, None] - w10[None, :]), axis=1)
        g = np.isfinite(d10[k]) & np.isfinite(d_opt) & (np.abs(w10[k] - w) < 5e-5)
        dd = (d_opt - d10[k])[g] * 1e6
        print(
            f"  bg beyond 8 - bg beyond 10 (optimal): mean {dd.mean():+.1f} +- {dd.std() / np.sqrt(g.sum()):.1f} ppm "
            f"over {g.sum()} columns"
        )
