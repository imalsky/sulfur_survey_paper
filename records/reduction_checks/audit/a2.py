"""Recompute the quadratic limb darkening of each bin with three minimum-mu cutoffs and compare it with the saved table.

Reads `ld_<det>.npy` and the bin edges; writes `ld_mu01_<det>.npy` (the mu_min = 0.1 coefficients).
"""

import numpy as np, warnings

warnings.filterwarnings("ignore")
from exotic_ld import StellarLimbDarkening

d = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/exotic_ld_data"
for det in ["nrs1", "nrs2"]:
    bins = np.loadtxt(f"/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b/{det}/bins.txt")
    ref = np.load(f"/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/audit/ld_{det}.npy")
    sld = StellarLimbDarkening(M_H=0.13, Teff=6304, logg=4.36, ld_model="stagger", ld_data_path=d, verbose=0)
    out = {}
    for mu in (0.1, 0.2, 0.0):
        rows = []
        for lo, hi in bins:
            try:
                u = sld.compute_quadratic_ld_coeffs(np.array([lo, hi]) * 1e4, "JWST_NIRSpec_G395H", mu_min=mu)
            except Exception as e:
                u = [np.nan, np.nan]
            rows.append(u)
        out[mu] = np.array(rows)
    print(det, "max |ref-mu0.2|", np.abs(out[0.2] - ref).max(0))
    print(" mu0.1-mu0.2: mean", (out[0.1] - out[0.2]).mean(0), " max abs", np.abs(out[0.1] - out[0.2]).max(0))
    print(" mu0.0-mu0.2: mean", (out[0.0] - out[0.2]).mean(0))
    print(" first, mid, last u(0.2):", out[0.2][0], out[0.2][len(bins) // 2], out[0.2][-1])
    np.save(f"/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/audit/ld_mu01_{det}.npy", out[0.1])
