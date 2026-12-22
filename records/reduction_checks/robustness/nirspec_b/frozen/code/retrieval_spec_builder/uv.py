"""Stellar UV file of a survey case: a MUSCLES SED scaled so its bolometric flux is sigma Teff^4 of the host."""

import numpy as np
from astropy.io import fits  # type: ignore[import-not-found,unused-ignore]  # astropy is not in the lint env
from nominal import KB, SIGMA
from numpy.typing import NDArray

H, C = 6.62607015e-27, 2.99792458e10  # erg s, cm/s (exact)
TAIL_DECADES = 4.0  # the blackbody tail runs this many decades redward of the SED's last point
TAIL_POINTS = 20001  # log-spaced points of the tail integral
NM = 1e-7  # cm per nm
ANGSTROM_PER_NM = 10.0  # the file gives wavelength in angstrom and flux per angstrom


def _trapezoid(y: NDArray[np.float64], x: NDArray[np.float64]) -> float:
    """Integrate y(x) by the trapezoid rule, with the arithmetic of numpy 1.26's `np.trapz` (numpy 2 renamed it)."""
    return float((np.diff(x) * (y[1:] + y[:-1]) / 2.0).sum())


def _planck_tail(lam_nm: float, teff: float) -> float:
    """Return the blackbody flux pi*B_lambda, erg/s/cm^2, from `lam_nm` (nm) out to `TAIL_DECADES` decades redward."""
    lam = np.logspace(np.log10(lam_nm), np.log10(lam_nm) + TAIL_DECADES, TAIL_POINTS) * NM  # cm
    b = 2 * H * C**2 / lam**5 / np.expm1(H * C / (lam * KB * teff))
    return float(np.pi * _trapezoid(b, lam))


def muscles_text(fits_path: str, teff: float) -> str:
    """Return the UV file text: wavelength in nm and flux in erg/s/cm^2/nm at the stellar surface, one header line.

    Parameters
    ----------
    fits_path : str
        MUSCLES SED file, wavelength in angstrom and flux in erg/s/cm^2/angstrom.
    teff : float
        Host effective temperature, K. The flux is scaled so that its integral plus the blackbody tail is sigma Teff^4.

    Returns
    -------
    str
        The file text.

    Raises
    ------
    ValueError
        The flux is negative or the wavelength is not increasing.
    """
    with fits.open(fits_path) as hdus:
        d = hdus[1].data
        wl_nm = np.asarray(d["WAVELENGTH"], float) / ANGSTROM_PER_NM
        f_nm = np.asarray(d["FLUX"], float) * ANGSTROM_PER_NM
    if np.any(f_nm < 0) or np.any(np.diff(wl_nm) <= 0):
        raise ValueError(f"{fits_path}: negative flux or unsorted wavelength; use the MUSCLES SED file as downloaded")
    earth_bol = _trapezoid(f_nm, wl_nm)
    tail_fraction = _planck_tail(wl_nm[-1], teff) / (SIGMA * teff**4)
    scale = SIGMA * teff**4 * (1.0 - tail_fraction) / earth_bol
    rows = ["# WL(nm)\tFlux(ergs/cm**2/s/nm)"]
    rows += [f"{w:.6e}\t{f * scale:.6e}" for w, f in zip(wl_nm, f_nm, strict=True)]
    return "\n".join(rows) + "\n"
