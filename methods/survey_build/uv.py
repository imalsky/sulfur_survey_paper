"""Stellar UV file of a survey case: a MUSCLES SED scaled so its bolometric flux is sigma Teff^4 of the host."""
import numpy as np
from astropy.io import fits

SIGMA = 5.670374e-5
H, C, KB = 6.62607015e-27, 2.99792458e10, 1.380649e-16


def planck_tail(lam_nm: float, teff: float) -> float:
    """Blackbody flux pi*B_lambda integrated from lam_nm to infinity, erg/s/cm^2."""
    lam = np.logspace(np.log10(lam_nm), np.log10(lam_nm) + 4.0, 20001) * 1e-7  # cm
    b = 2 * H * C**2 / lam**5 / np.expm1(H * C / (lam * KB * teff))
    return float(np.pi * np.trapz(b, lam))


def muscles_text(fits_path: str, teff: float) -> str:
    """Wavelength in nm and flux in erg/s/cm^2/nm at the stellar surface, one header line."""
    d = fits.open(fits_path)[1].data
    wl_nm = np.asarray(d["WAVELENGTH"], float) / 10.0
    f_nm = np.asarray(d["FLUX"], float) * 10.0
    if np.any(f_nm < 0) or np.any(np.diff(wl_nm) <= 0):
        raise ValueError(f"{fits_path}: negative flux or unsorted wavelength")
    earth_bol = np.trapz(f_nm, wl_nm)
    tail_fraction = planck_tail(wl_nm[-1], teff) / (SIGMA * teff**4)
    scale = SIGMA * teff**4 * (1.0 - tail_fraction) / earth_bol
    rows = ["# WL(nm)\tFlux(ergs/cm**2/s/nm)"] + [f"{w:.6e}\t{f * scale:.6e}" for w, f in zip(wl_nm, f_nm)]
    return "\n".join(rows) + "\n"
