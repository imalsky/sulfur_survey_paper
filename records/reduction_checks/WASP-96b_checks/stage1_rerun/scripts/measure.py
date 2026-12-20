"""WASP-96b NRS1: transit depth of each Stage 1-3 variant against the baseline rerun and the paper's light curves.

Each variant's Stage 4 pub LCData (Eureka! binned light curves on bins_pub.txt, its clip mask kept) and the paper's
exoTEDRF box spectra (Zenodo 17065171), summed over the pixels whose centre falls in each bin, are fitted with one
model: batman quadratic transit times (c0 + c1 (t - tmid)), Rp/R*, c0, c1 free, least squares, with the paper's
Table 1 orbit and quadratic Stagger coefficients fixed (the "pub" setup of w96_offsets/scripts/grid_fit.py, whose
functions are copied here). White light: the sum of the bins, integrations with any clipped bin dropped.

usage: measure.py OUT_CSV BASE_NAME NAME=LCDATA_PATH [NAME=LCDATA_PATH ...]
Prints, per light-curve set: white depth, mean bin depth, and both minus BASE_NAME and minus the paper's curves
(mean +- standard error over bins).
"""

import sys

import batman
import h5py
import numpy as np
import pandas as pd
from astropy.io import fits
from exotic_ld import StellarLimbDarkening
from scipy.optimize import least_squares

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
ZEN = P + "/scratch/par/w96_offsets/zen/WASP-96b_Zenodo"
LD_DIR = P + "/data/reduction_reference_files/exotic_ld_data"
PERIOD = 3.425256402
PUB_ORBIT = dict(t0=60532.28316, a=8.989022994, inc=85.34301656)
STAGGER = dict(M_H=0.14, Teff=5500, logg=4.42)
DET = "nrs1"


def ours_lc(path):
    with h5py.File(path) as f:
        return dict(
            time=f["time"][:],
            flux=f["data"][:],
            mask=f["mask"][:].astype(bool),
            lo=f["wave_low"][:],
            hi=f["wave_hi"][:],
        )


def theirs_lc(lo, hi):
    h = fits.open(f"{ZEN}/Light_Curves/WASP-96_{DET}_box_spectra_fullres.fits")
    wave, flux, time = h[1].data, h[3].data, h[5].data
    good = np.isfinite(wave)
    out = np.empty((len(lo), len(time)))
    for k, (a, b) in enumerate(zip(lo, hi)):
        m = good & (wave >= a) & (wave < b)
        out[k] = np.nansum(flux[:, m], axis=1)
    return dict(time=time, flux=out, mask=np.zeros(out.shape, bool))


def stagger_quad(lo, hi):
    sld = StellarLimbDarkening(ld_model="stagger", ld_data_path=LD_DIR, verbose=0, **STAGGER)
    return np.array([sld.compute_quadratic_ld_coeffs([a * 1e4, b * 1e4], "JWST_NIRSpec_G395H") for a, b in zip(lo, hi)])


def fit(time, flux, mask, u):
    keep = np.logical_not(mask) & np.isfinite(flux)
    t, y = time[keep].astype("<f8"), flux[keep].astype("<f8")
    y = y / np.median(y)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = (
        PUB_ORBIT["t0"],
        PERIOD,
        0.119,
        PUB_ORBIT["a"],
        PUB_ORBIT["inc"],
        0.0,
        90.0,
    )
    p.limb_dark, p.u = "quadratic", list(u)
    m = batman.TransitModel(p, t)
    tm = t - t.mean()
    sig = np.std(np.diff(y)) / np.sqrt(2)

    def resid(x):
        p.rp = x[0]
        return ((x[1] + x[2] * tm) * m.light_curve(p) - y) / sig

    s = least_squares(resid, [0.119, 1.0, 0.0], x_scale=[1e-3, 1e-4, 1e-3], xtol=1e-12, ftol=1e-12)
    return s.x[0] ** 2 * 1e6


def main():
    out_csv, base = sys.argv[1], sys.argv[2]
    sets = dict(a.split("=", 1) for a in sys.argv[3:])
    lcs = {k: ours_lc(v) for k, v in sets.items()}
    lo, hi = lcs[base]["lo"], lcs[base]["hi"]
    for k, lc in lcs.items():
        if not (np.array_equal(lc["lo"], lo) and np.array_equal(lc["hi"], hi)):
            raise ValueError(f"{k}: bins differ from {base}")
    lcs["paper"] = theirs_lc(lo, hi)
    u = stagger_quad(lo, hi)
    u_white = stagger_quad([lo.min()], [hi.max()])[0]
    rows, white = [], {}
    for k, lc in lcs.items():
        anym = lc["mask"].any(axis=0)
        white[k] = fit(lc["time"], lc["flux"].sum(axis=0), anym, u_white)
        for ch in range(len(lo)):
            rows.append(
                dict(
                    set=k,
                    ch=ch,
                    lo=lo[ch],
                    hi=hi[ch],
                    depth=fit(lc["time"], lc["flux"][ch], lc["mask"][ch], u[ch]),
                    n_clipped=int(lc["mask"][ch].sum()),
                )
            )
    df = pd.DataFrame(rows)
    df.to_csv(out_csv, index=False)
    d = df.pivot(index="ch", columns="set", values="depth")
    for k in lcs:
        line = f"{k:14s} white {white[k]:9.1f}  bins {d[k].mean():9.1f}"
        for ref in (base, "paper"):
            if ref != k:
                diff = d[k] - d[ref]
                line += (
                    f" | -{ref}: white {white[k] - white[ref]:+7.1f}  bins {diff.mean():+7.1f} +- "
                    f"{diff.std(ddof=1) / np.sqrt(len(diff)):5.1f}"
                )
        print(line)


if __name__ == "__main__":
    main()
