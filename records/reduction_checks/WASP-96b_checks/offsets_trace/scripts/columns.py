"""Model-free depth per detector column: ours (Stage 3 optspec) against the paper's exoTEDRF box spectra.

Per column: proxy depth = 1 - median(flux in the flat bottom) / median(flux out of transit), each light curve
first divided by a line fitted to the out-of-transit points (removes the linear trend). Columns are matched by
wavelength. Prints the binned difference of the proxies (ours - theirs) against wavelength, against our
column flux and against our background-to-flux ratio (skylev times the aperture width over optspec), and the
two regressions that separate an additive cause (difference grows as 1/flux) from a fractional one (flat).

Writes columns_nrs1.txt and columns_nrs2.txt to out/ of this record folder.
The first argument is the folder where the Zenodo archive is unpacked (unzip of
records/published_spectra/raw/zenodo_17065171/WASP-96b_Zenodo.zip); it holds WASP-96b_Zenodo/.

usage: columns.py ZEN_PARENT
"""

import glob
import sys
from pathlib import Path

import h5py
import numpy as np
from astropy.io import fits

PAPER = Path(__file__).resolve().parents[5]
OUT = Path(__file__).resolve().parents[1] / "out"
RED = PAPER / "data/inhouse_reductions/WASP-96b"
ZEN = Path(sys.argv[1]).resolve() / "WASP-96b_Zenodo"
T0, PER, A, INC = 60532.28316, 3.425256402, 8.989022994, 85.34301656
APERTURE = 9  # spec_hw 4: 2 * 4 + 1 rows


def contact_phases(t):
    """Masks of out-of-transit and flat-bottom times for the published orbit, and the impact parameter."""
    b = A * np.cos(np.radians(INC))
    rp = 0.119
    z = A * np.sqrt(
        np.sin(2 * np.pi * (t - T0) / PER) ** 2 + (np.cos(np.radians(INC)) * np.cos(2 * np.pi * (t - T0) / PER)) ** 2
    )
    return z > 1 + rp + 0.01, z < 1 - rp - 0.01, b


def proxy(time, flux):
    """Per-column model-free depth: 1 - flat-bottom median / out-of-transit median, after dividing out a line."""
    out, inn, _ = contact_phases(time)
    good = np.isfinite(flux).all(axis=0) & (np.nanmedian(flux, axis=0) > 0)
    d = np.full(flux.shape[1], np.nan)
    for c in np.flatnonzero(good):
        y = flux[:, c]
        p = np.polyfit(time[out] - T0, y[out], 1)
        r = y / np.polyval(p, time - T0)
        d[c] = 1 - np.median(r[inn])
    return d


if __name__ == "__main__":
    for det in ("nrs1", "nrs2"):
        f = h5py.File(glob.glob(f"{RED}/{det}/Stage3/S3_2026-12-16_*/ap4_bg8/*SpecData.h5")[0])
        t_o = f["time"][:].astype("<f8")
        w_o = f["wave_1d"][:].astype("<f8")
        fl_o = f["optspec"][:].astype("<f8")
        msk = f["optmask"][:].astype(bool)
        fl_o[msk] = np.nan
        sky = f["skylev"][:].astype("<f8")
        h = fits.open(f"{ZEN}/Light_Curves/WASP-96_{det}_box_spectra_fullres.fits")
        w_t, fl_t, t_t = h[1].data.astype("<f8"), h[3].data.astype("<f8"), h[5].data.astype("<f8")
        out, inn, b = contact_phases(t_o)
        print(f"{det}: {out.sum()} out-of-transit and {inn.sum()} flat-bottom integrations (b {b:.3f})")
        d_o, d_t = proxy(t_o, fl_o), proxy(t_t, fl_t)
        ok_w = np.isfinite(w_t)
        j = np.argmin(np.abs(w_o[:, None] - np.where(ok_w, w_t, np.inf)[None, :]), axis=1)
        dw = np.abs(w_o - w_t[j])
        good = np.isfinite(d_o) & np.isfinite(d_t[j]) & (dw < 2e-4)
        diff = (d_o - d_t[j]) * 1e6
        flux = np.nanmedian(fl_o[out], axis=0)
        flux_t = np.nanmedian(fl_t[out], axis=0)[j]
        bgfrac = np.nanmedian(sky[out], axis=0) * APERTURE / flux
        # Robust: drop 5-sigma outliers of the difference
        m = good & (
            np.abs(diff - np.nanmedian(diff[good]))
            < 5 * 1.4826 * np.nanmedian(np.abs(diff[good] - np.nanmedian(diff[good])))
        )
        print(
            f"  matched columns {good.sum()}, kept {m.sum()}; median wavelength step to their column "
            f"{np.median(dw[good]):.2e} um"
        )
        print(
            f"  proxy depth ours {np.median(d_o[m]) * 1e6:.0f}, theirs {np.median(d_t[j][m]) * 1e6:.0f}, difference: "
            f"median {np.median(diff[m]):+.1f}, mean {np.mean(diff[m]):+.1f} +- "
            f"{np.std(diff[m]) / np.sqrt(m.sum()):.1f} ppm"
        )
        print(
            f"  ratio of out-of-transit flux ours/theirs: median {np.median(flux[m] / flux_t[m]):.4f}; our background "
            f"(skylev x {APERTURE} rows) / flux: median {np.median(bgfrac[m]):+.5f}, range "
            f"{np.percentile(bgfrac[m], 5):+.5f} to {np.percentile(bgfrac[m], 95):+.5f}"
        )
        # fractional vs additive: diff = k0 * depth + k1 * depth / flux  (depth taken as theirs per column)
        X = np.vstack([np.ones(m.sum()), 1e4 / flux[m]]).T
        coef, *_ = np.linalg.lstsq(X, diff[m], rcond=None)
        res = diff[m] - X @ coef
        cov = np.linalg.inv(X.T @ X) * np.var(res)
        print(
            f"  diff = a + c * (1e4 / flux): a {coef[0]:+.1f} +- {np.sqrt(cov[0, 0]):.1f} ppm, c {coef[1]:+.1f} +- "
            f"{np.sqrt(cov[1, 1]):.1f}; "
            f"flux spans {np.percentile(flux[m], 5):.0f} to {np.percentile(flux[m], 95):.0f}"
        )
        X2 = np.vstack([np.ones(m.sum()), bgfrac[m]]).T
        coef2, *_ = np.linalg.lstsq(X2, diff[m], rcond=None)
        print(f"  diff = a + k * bgfrac: a {coef2[0]:+.1f}, k {coef2[1] / 1e6:+.4f} (depth units per unit bgfrac)")
        edges = np.linspace(np.nanmin(w_o[m]), np.nanmax(w_o[m]), 7)
        for a, c in zip(edges[:-1], edges[1:]):
            s = m & (w_o >= a) & (w_o < c)
            print(
                f"    {a:.2f}-{c:.2f} um: n {s.sum():4d}, diff {np.mean(diff[s]):+7.1f} +- "
                f"{np.std(diff[s]) / np.sqrt(s.sum()):5.1f} ppm, "
                f"flux {np.median(flux[s]):8.0f}, bgfrac {np.median(bgfrac[s]):+.5f}"
            )
        np.savetxt(
            OUT / f"columns_{det}.txt",
            np.column_stack([w_o, d_o * 1e6, d_t[j] * 1e6, flux, bgfrac, m]),
            header="wave_um depth_ours_ppm depth_theirs_ppm flux_ours bg_over_flux kept",
            fmt="%.6g",
        )
