"""The HAT-P-12b SOSS record's per-bin limb darkening, recomputed as its fit_lcurves.py does (lines 350-425):
ExoTiC-LD StellarLimbDarkening(M_H -0.20, Teff 4665, logg 4.614, 'stagger') with its default nearest-node
interpolation, 'custom' throughput from jwst_niriss_spectrace_0023.fits (order 1 = HDU 1), quadratic law, default
mu_min. Downloads are disabled: the call fails if the node is not on disk. Record ran exotic-ld 3.2.0; here 3.2.1.
"""
import sys

import numpy as np
from astropy.io import fits

import exotic_ld.ld_grids as G
import exotic_ld.ld_computation as C
import mylib as M


def _no_download(*a, **k):
    raise RuntimeError(f"download attempted: {a}")


G.download = _no_download
C.download = _no_download
LD = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/reduction_reference_files/exotic_ld_data"
TRACE = ("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/soss_fixes/gh_repos/exoTEDRF/exoTEDRF-HEAD/"
         "files/jwst_niriss_spectrace_0023.fits")
v = M.load("HAT-P-12b_SOSS", "order1")
with fits.open(TRACE) as h:
    w, thr = h[1].data["WAVELENGTH"] * 1e4, h[1].data["THROUGHPUT"]
sld = C.StellarLimbDarkening(-0.20, 4665, 4.614, "stagger", LD, verbose=2)
u = np.array([sld.compute_quadratic_ld_coeffs([a * 1e4, b * 1e4], "custom", w, thr) for a, b in zip(v["lo"], v["hi"])])
np.save(f"{M.DIR}/ld_hatp12b_record_stagger.npy", u)
print("record-style Stagger u1,u2 first/last:", u[0], u[-1])
print("production (Stage 4) first/last:", v["ld"][0], v["ld"][-1])
print("mean u1, u2 record-style", u.mean(0), " production", v["ld"].mean(0))
sys.stdout.flush()
