"""Binned light curves of HAT-P-12b MIRI from our Stage 3 (optspec or stdspec) on the CASCADe pinned bins.

build(kind, bins) -> dict(t, flux[nb,nt], err[nb,nt], mask[nb,nt], wave, pos, width)
Columns: those whose wave_1d lies in [lo, hi), minus the Stage 4 mask_columns (detector x values) and columns
with any non-finite value. Binned 5-sigma clip against a 20-point rolling median (Stage 4 clip_binned), masked.
"""
import glob

import numpy as np
import pandas as pd
import xarray as xr

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
TOP = f"{PAPER}/data/inhouse_reductions/HAT-P-12b_MIRI_LRS/mirimage"
S3 = glob.glob(f"{TOP}/Stage3/*/ap5_bg11/*SpecData.h5")[0]
S4PUB = glob.glob(f"{TOP}/Stage4_pub/*/ap5_bg11/*LCData.h5")[0]
PINNED = f"{PAPER}/records/published_spectra/pass_bar_references/HAT-P-12b/MIRI_LRS_Heinke_pinned.csv"
MASK_X = [192, 193, 194, 351, 352, 353]


def pinned_bins():
    p = pd.read_csv(PINNED)
    return p[["wave_low", "wave_hig"]].to_numpy()


def clip(f, nsig=5.0, box=20):
    s = pd.Series(f)
    med = s.rolling(box, center=True, min_periods=1).median().to_numpy()
    r = f - med
    m = np.zeros(len(f), bool)
    for _ in range(20):
        sd = np.nanstd(np.where(m, np.nan, r))
        new = np.abs(r) > nsig * sd
        if (new == m).all():
            break
        m = new
    return m


def build(kind="optspec", bins=None, cascade=False):
    """cascade=True: each column scaled by (wave/7.5)^4 and the bin is the column mean (JWST.py get_spectra and
    utilities._rebin_spectra), so channel fluxes are comparable; else the column sum."""
    d = xr.open_dataset(S3)
    bins = pinned_bins() if bins is None else bins
    w = d.wave_1d.values
    x = d.x.values
    var = {"optspec": ("optspec", "opterr", False), "stdspec": ("stdspec", "stdvar", True)}[kind]
    F = d[var[0]].values.astype(float)
    E = d[var[1]].values.astype(float)
    if var[2]:
        E = np.sqrt(E)
    good_col = np.logical_not(np.isin(x, MASK_X)) & np.all(np.isfinite(F), axis=0) & np.all(np.isfinite(E), axis=0)
    nb, nt = len(bins), F.shape[0]
    flux, err, mask = np.zeros((nb, nt)), np.zeros((nb, nt)), np.zeros((nb, nt), bool)
    ncol = []
    for i, (lo, hi) in enumerate(bins):
        sel = good_col & (w >= lo) & (w < hi)
        ncol.append(int(sel.sum()))
        sc = (w[sel] / 7.5) ** 4 if cascade else np.ones(sel.sum())
        div = sel.sum() if cascade else 1.0
        flux[i] = (F[:, sel] * sc).sum(axis=1) / div
        err[i] = np.sqrt(((E[:, sel] * sc) ** 2).sum(axis=1)) / div
        mask[i] = clip(flux[i])
    if cascade:
        # JWST.py get_spectra: data_unit set to the sigma-clipped mean signal, which divides data and errors by it
        from astropy.stats import sigma_clipped_stats
        mean_signal = sigma_clipped_stats(flux, sigma=3, maxiters=10)[0]
        flux, err = flux / mean_signal, err / mean_signal
    return dict(t=d.time.values.astype(float), flux=flux, err=err, mask=mask, wave=bins.mean(axis=1), bins=bins,
                pos=d.centroid_y.values.astype(float), width=d.centroid_sy.values.astype(float), ncol=ncol)
