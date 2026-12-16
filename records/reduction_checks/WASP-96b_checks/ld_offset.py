"""WASP-96b: the depth offset that the limb-darkening treatment alone gives.

The published Eureka! reduction fixed the 4-parameter law from ExoTiC-LD (Stagger, Teff 5500 K,
[M/H] 0.14, logg 4.42). This reduction fixes the quadratic law from the same grid at Teff 5540 K.
A noise-free light curve made with the 4-parameter law is fitted with the quadratic one on the
same orbit, Rp/R* and a linear baseline free. Prints fitted minus true depth, in ppm.

usage: ld_offset.py EXOTIC_LD_DATA_DIR
"""

import sys

import batman
import numpy as np
from exotic_ld import StellarLimbDarkening
from scipy.optimize import least_squares

PERIOD_D, A_RS, INC_DEG, TRUE_DEPTH = 3.425256402, 8.989022994, 85.34301656, 0.0142
BANDS_UM = {"nrs1": ("JWST_NIRSpec_G395H", 2.80, 3.72), "nrs2": ("JWST_NIRSpec_G395H", 3.83, 5.17)}
time_d = np.linspace(-2.45, 2.45, 152) / 24


def model(rp, law, u):
    """Return the transit light curve on the visit's time grid for a radius ratio and limb-darkening law."""
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.limb_dark, p.u = (
        0.0,
        PERIOD_D,
        rp,
        A_RS,
        INC_DEG,
        0.0,
        90.0,
        law,
        list(u),
    )
    return batman.TransitModel(p, time_d).light_curve(p)


direc = sys.argv[1]
published = StellarLimbDarkening(M_H=0.14, Teff=5500, logg=4.42, ld_model="stagger", ld_data_path=direc, verbose=0)
ours = StellarLimbDarkening(M_H=0.14, Teff=5540, logg=4.42, ld_model="stagger", ld_data_path=direc, verbose=0)
for det, (mode, lo, hi) in BANDS_UM.items():
    band = [lo * 1e4, hi * 1e4]  # angstrom
    u4 = published.compute_4_parameter_non_linear_ld_coeffs(band, mode)
    u2 = ours.compute_quadratic_ld_coeffs(band, mode, mu_min=0.2)
    truth = model(np.sqrt(TRUE_DEPTH), "nonlinear", u4)
    fit = least_squares(
        lambda x: (x[1] + x[2] * time_d) * model(x[0], "quadratic", u2) - truth,
        [0.119, 1.0, 0.0],
        x_scale=[1e-3, 1e-4, 1e-3],
        xtol=1e-14,
        ftol=1e-14,
    )
    print(
        f"{det}: quadratic {np.round(u2, 4).tolist()}, 4-parameter {np.round(u4, 4).tolist()}; depth with ours minus "
        f"depth with the published law {1e6 * (fit.x[0] ** 2 - TRUE_DEPTH):+.0f} ppm "
        f"(fit residual rms {1e6 * np.std(fit.fun):.0f} ppm)"
    )
