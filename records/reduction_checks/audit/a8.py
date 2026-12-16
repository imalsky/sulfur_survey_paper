"""Check that the limb-darkening code returns coefficients for one wavelength bin with each interpolation mode."""

import numpy as np
from exotic_ld import StellarLimbDarkening

d = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/exotic_ld_data"
sld = StellarLimbDarkening(M_H=0.13, Teff=6304, logg=4.36, ld_model="stagger", ld_data_path=d, verbose=2)
print(sld.compute_quadratic_ld_coeffs(np.array([3.0, 3.2]) * 1e4, "JWST_NIRSpec_G395H", mu_min=0.2))
sld = StellarLimbDarkening(
    M_H=0.13, Teff=6304, logg=4.36, ld_model="stagger", ld_data_path=d, verbose=2, interpolate_type="trilinear"
)
try:
    print(sld.compute_quadratic_ld_coeffs(np.array([3.0, 3.2]) * 1e4, "JWST_NIRSpec_G395H", mu_min=0.2))
except Exception as e:
    print("trilinear failed", repr(e)[:200])
