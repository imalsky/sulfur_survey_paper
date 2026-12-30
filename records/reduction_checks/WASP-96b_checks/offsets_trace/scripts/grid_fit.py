"""WASP-96b G395H: split our depth offset into light curves (Stages 1-3) and fit (orbit, limb darkening).

Light curves: ours (Stage 4 pub LCData, binned by Eureka! on bins_pub.txt, its clip mask kept) and the paper's
exoTEDRF box spectra from Zenodo 17065171 (Light_Curves/WASP-96_nrsN_box_spectra_fullres.fits), summed here
over the pixels whose centre falls in each bin. Fit: batman quadratic transit times (c0 + c1 (t - tmid)), Rp/R*,
c0, c1 free, least squares, unweighted (each bin's errors are near-constant in time), clipped points dropped.

Setups:
  ours      our per-detector orbit (orbit.json) and our coefficients (LCData exotic-ld_quad, MPS-ATLAS, fixed)
  pub       the paper's Table 1 orbit and quadratic Stagger coefficients (ExoTiC-LD, Teff 5500, [M/H] 0.14,
            logg 4.42), fixed
  pub_prior as pub, with u1, u2 free under Gaussian priors of width 0.2 on the Stagger values (their PriorLD)
  pub_nl4   the paper's orbit and the 4-parameter Stagger coefficients, fixed (the paper's Eureka! fit)
  orbit     the paper's orbit with our coefficients;  ld   our orbit with the Stagger coefficients
Prints, per detector, the mean depth of each (light curves, setup) and writes the per-bin table.

Writes grid_fit.csv (or grid_fit_table.csv) to out/ of this record folder.
The first argument is the folder where the Zenodo archive is unpacked (unzip of
records/published_spectra/raw/zenodo_17065171/WASP-96b_Zenodo.zip); it holds WASP-96b_Zenodo/.

usage: grid_fit.py ZEN_PARENT [table]   ('table' bins on the paper's R300 table bins instead of
                                         bins_pub.txt; only their light curves can be fitted there)
"""

import glob
import json
import sys
from pathlib import Path

import batman
import h5py
import numpy as np
import pandas as pd
from astropy.io import fits
from exotic_ld import StellarLimbDarkening
from scipy.optimize import least_squares

P = Path(__file__).resolve().parents[5]
OUT = Path(__file__).resolve().parents[1] / "out"
RED = P / "data/inhouse_reductions/WASP-96b"
ZEN = Path(sys.argv[1]).resolve() / "WASP-96b_Zenodo"
LD_DIR = P / "data/reduction_reference_files/exotic_ld_data"
PERIOD = 3.425256402
PUB_ORBIT = dict(t0=60532.28316, a=8.989022994, inc=85.34301656)
STAGGER = dict(M_H=0.14, Teff=5500, logg=4.42)
LD_PRIOR_WIDTH = 0.2
LD_MIN_UM = 2.87  # ExoTiC-LD's G395H throughput starts here; table bins below it are skipped


def our_orbit(det):
    """Our per-detector orbit (t0, a/R*, inclination) from orbit.json."""
    o = json.load(open(RED / "orbit.json"))["detectors"][det]
    return dict(t0=o["t0_bmjd"], a=o["a_rs"], inc=o["inc"])


def ours_lc(det):
    """Our Stage 4 pub light curves of a detector: time, binned flux, clip mask, bin edges, LD coefficients."""
    f = h5py.File(glob.glob(f"{RED}/{det}/Stage4_pub/*/ap4_bg8/*LCData.h5")[0])
    return dict(
        time=f["time"][:],
        flux=f["data"][:],
        mask=f["mask"][:].astype(bool),
        lo=f["wave_low"][:],
        hi=f["wave_hi"][:],
        u_ours=f["exotic-ld_quad"][:],
    )


def theirs_lc(det, lo, hi):
    """The paper's box-spectrum light curves summed over the pixels whose wavelength falls in each bin."""
    h = fits.open(f"{ZEN}/Light_Curves/WASP-96_{det}_box_spectra_fullres.fits")
    wave, flux, time = h[1].data, h[3].data, h[5].data
    good = np.isfinite(wave)
    out = np.empty((len(lo), len(time)))
    npix = np.empty(len(lo), int)
    for k, (a, b) in enumerate(zip(lo, hi)):
        m = good & (wave >= a) & (wave < b)
        npix[k] = m.sum()
        out[k] = np.nansum(flux[:, m], axis=1)
    return dict(time=time, flux=out, mask=np.zeros(out.shape, bool), npix=npix)


def stagger_quad(lo, hi):
    """Quadratic Stagger limb-darkening coefficients for each bin."""
    sld = StellarLimbDarkening(ld_model="stagger", ld_data_path=LD_DIR, verbose=0, **STAGGER)
    return np.array([sld.compute_quadratic_ld_coeffs([a * 1e4, b * 1e4], "JWST_NIRSpec_G395H") for a, b in zip(lo, hi)])


def stagger_nl4(lo, hi):
    """Four-parameter non-linear Stagger limb-darkening coefficients for each bin."""
    sld = StellarLimbDarkening(ld_model="stagger", ld_data_path=LD_DIR, verbose=0, **STAGGER)
    return np.array(
        [sld.compute_4_parameter_non_linear_ld_coeffs([a * 1e4, b * 1e4], "JWST_NIRSpec_G395H") for a, b in zip(lo, hi)]
    )


def fit(time, flux, mask, orbit, u, prior=False):
    """Fit Rp/R* with a linear baseline (limb darkening optionally free under priors); return the depth in ppm."""
    keep = np.logical_not(mask) & np.isfinite(flux)
    t, y = time[keep].astype("<f8"), flux[keep].astype("<f8")  # batman reads native byte order only
    y = y / np.median(y)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = orbit["t0"], PERIOD, 0.119, orbit["a"], orbit["inc"], 0.0, 90.0
    p.limb_dark, p.u = ("quadratic" if len(u) == 2 else "nonlinear"), list(u)
    m = batman.TransitModel(p, t)
    tm = t - t.mean()
    sig = np.std(np.diff(y)) / np.sqrt(2)

    def resid(x):
        p.rp = x[0]
        if prior:
            p.u = [x[3], x[4]]
        r = ((x[1] + x[2] * tm) * m.light_curve(p) - y) / sig
        if prior:
            r = np.concatenate([r, (np.asarray(x[3:5]) - u) / LD_PRIOR_WIDTH])
        return r

    x0 = [0.119, 1.0, 0.0] + (list(u) if prior else [])
    s = least_squares(resid, x0, x_scale=[1e-3, 1e-4, 1e-3] + ([0.05, 0.05] if prior else []), xtol=1e-12, ftol=1e-12)
    return s.x[0] ** 2 * 1e6


def main():
    """Fit every bin of both detectors under every setup, write the per-bin table and print the mean depths."""
    on_table = len(sys.argv) > 2 and sys.argv[2] == "table"
    rows = []
    for det in ("nrs1", "nrs2"):
        if on_table:
            t = pd.read_csv(
                f"{ZEN}/Transmission_Spectra/WASP-96b_NIRSpec_G395H_{det.upper()}_transmission_spectrum_PriorLD_Slope_R300.csv",
                comment="#",
            )
            t = t[t.wave - t.wave_err >= LD_MIN_UM]
            lo, hi = (t.wave - t.wave_err).to_numpy(), (t.wave + t.wave_err).to_numpy()
            lcs = {"theirs": theirs_lc(det, lo, hi)}
            u_ours = None
        else:
            o = ours_lc(det)
            lo, hi, u_ours = o["lo"], o["hi"], o["u_ours"]
            lcs = {"ours": o, "theirs": theirs_lc(det, lo, hi)}
        u_pub = stagger_quad(lo, hi)
        oo, po = our_orbit(det), PUB_ORBIT
        setups = {
            "pub": (po, u_pub, False),
            "pub_prior": (po, u_pub, True),
            "pub_nl4": (po, stagger_nl4(lo, hi), False),
        }
        if u_ours is not None:
            setups.update(ours=(oo, u_ours, False), orbit=(po, u_ours, False), ld=(oo, u_pub, False))
        for k in range(len(lo)):
            row = dict(det=det, ch=k, lo=lo[k], hi=hi[k], u1_pub=u_pub[k][0], u2_pub=u_pub[k][1])
            if u_ours is not None:
                row.update(u1_ours=u_ours[k][0], u2_ours=u_ours[k][1])
            for name, lc in lcs.items():
                for s, (orb, u, pr) in setups.items():
                    row[f"{name}_{s}"] = fit(lc["time"], lc["flux"][k], lc["mask"][k], orb, u[k], pr)
            rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / ("grid_fit_table.csv" if on_table else "grid_fit.csv"), index=False)
    cols = [c for c in df.columns if c.startswith(("ours_", "theirs_"))]
    for det, g in df.groupby("det"):
        print(det, " ".join(f"{c} {g[c].mean():.1f}" for c in cols))


if __name__ == "__main__":
    main()
