"""Reviewer helpers: independent of the study's coeffs.py, bias.py and survey_setup.py.

Reads the grid files directly; calls ExoTiC-LD with downloads disabled; own batman fit.
"""

import os
from pathlib import Path

import batman
import exotic_ld.ld_computation as ldc
import exotic_ld.ld_grids as ldg
import numpy as np
import pandas as pd
from exotic_ld import StellarLimbDarkening
from scipy.optimize import least_squares

PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
DATA = PAPER / "scratch/ld_grids/exotic_ld_data_extra"


def _no_download(*a, **k):
    raise RuntimeError(f"download refused (reviewer is read-only): {a[:2]}")


ldc.download = _no_download
ldg.download = _no_download


def node_path(grid, mh, teff, logg):
    """Path of the spectra file of one grid node."""
    mh = 0.0 if mh == 0 else mh
    return (
        DATA / grid / f"MH{round(mh, 2)}" / f"teff{int(round(teff))}" / f"logg{round(logg, 1)}" / f"{grid}_spectra.dat"
    )


def read_node(grid, mh, teff, logg):
    """Read one node file: wavelengths, mu values and the intensity table."""
    p = node_path(grid, mh, teff, logg)
    mus = np.loadtxt(p, skiprows=1, max_rows=1)
    d = np.loadtxt(p, skiprows=2)
    return d[:, 0], mus, d[:, 1:]


def sld(grid, mh, teff, logg, interp="nearest"):
    """Build an ExoTiC-LD stellar limb-darkening object on a grid of the extra data folder."""
    return StellarLimbDarkening(
        mh, teff, logg, grid, str(DATA), interpolate_type=interp, verbose=2 if os.environ.get("RV_VERBOSE") else 0
    )


def custom(wl, mus, inten):
    """Build an ExoTiC-LD object from a given wavelength, mu and intensity table."""
    return StellarLimbDarkening(
        ld_model="custom",
        ld_data_path=str(DATA),
        custom_wavelengths=wl,
        custom_mus=mus,
        custom_stellar_model=inten,
        verbose=0,
    )


def quad(s, lo_um, hi_um, mode, mu_min=0.1, cw=None, ct=None):
    """Quadratic limb-darkening coefficients of one wavelength bin given in micron."""
    return np.array(s.compute_quadratic_ld_coeffs([lo_um * 1e4, hi_um * 1e4], mode, cw, ct, mu_min=mu_min))


def r100_edges(lo, hi, R=100.0):
    """Bin edges between lo and hi spaced evenly in log wavelength at resolving power R."""
    n = round(np.log(hi / lo) * R)
    return np.geomspace(lo, hi, n + 1)


def star(name):
    """Stellar and orbital parameters of one planet from the reduction parameter table."""
    p = pd.read_csv(PAPER / "records/planet_parameters/reduction_params.csv").set_index("pl_name").loc[name]
    return dict(
        teff=float(p.st_teff),
        logg=float(p.st_logg),
        mh=float(p.st_met),
        per=float(p.pl_orbper),
        a=float(p.pl_ratdor),
        inc=float(p.pl_orbincl),
        rp=float(p.pl_ratror),
    )


def window_visits(name, prog, obs):
    """Start and end of a visit in hours from mid-transit."""
    v = pd.read_csv(PAPER / "records/planet_selection/new_mode_visits/visits.csv")
    r = v[(v.planet == name) & (v.program == prog) & (v.observation == obs)].iloc[0]
    dur, off = float(r.duration_h), float(r.tc_minus_exp_mid_h)
    return -off - dur / 2, -off + dur / 2


class Fit:
    """Transit light curve on the visit window and the depth bias of a fixed limb-darkening fit."""

    def __init__(self, st, w, cadence_s=30.0, law="quadratic"):
        self.t = np.arange(w[0], w[1], cadence_s / 3600.0) / 24.0
        self.st = st
        self.law = law

    def model(self, rp, u, law=None):
        """Batman light curve for a radius ratio and limb-darkening coefficients."""
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 0.0, self.st["per"], rp, self.st["a"], self.st["inc"], 0.0, 90.0
        p.limb_dark, p.u = law or self.law, list(u)
        return batman.TransitModel(p, self.t).light_curve(p)

    def bias(self, u_true, u_fit, law_true="quadratic"):
        """ppm: fitted minus true depth; truth with u_true (law_true), fit quadratic u_fit fixed, rp + line free."""
        rp0 = self.st["rp"]
        data = self.model(rp0, u_true, law_true)
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 0.0, self.st["per"], rp0, self.st["a"], self.st["inc"], 0.0, 90.0
        p.limb_dark, p.u = "quadratic", list(u_fit)
        m = batman.TransitModel(p, self.t)

        def res(x):
            p.rp = x[0]
            return m.light_curve(p) * (x[1] + x[2] * self.t) - data

        r = least_squares(res, [rp0, 1.0, 0.0], x_scale=[0.01, 1e-3, 1e-3], xtol=1e-14, ftol=1e-14, gtol=1e-14)
        return (r.x[0] ** 2 - rp0**2) * 1e6
