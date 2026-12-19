"""Quadratic limb darkening of our 25 pub bins from the Stagger grid (ExoTiC-LD), beside the production MPS1 values.

usage: python -I ld_stagger.py
The published HAT-P-12b reductions (TEATRO and CASCADe on NIRSpec, Crouzet et al. 2025 Sec. 3.2) take quadratic
coefficients from ExoTETHyS with the Stagger 2018 grid; this is the nearest on disk: ExoTiC-LD's Stagger grid,
[M/H] 0 (the only metallicity on disk), Teff 4650, log g 4.61, MIRI LRS throughput, mu_min 0.1 as production.
Writes ld_stagger_u.txt (u1 u2 per channel) and ld_compare.csv.
"""
import glob

import h5py
import numpy as np
import pandas as pd
from exotic_ld import StellarLimbDarkening

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
OUT = W + "scratch/h12_miri_why/"
bins = np.loadtxt(W + "data/inhouse_reductions/HAT-P-12b_MIRI_LRS/mirimage/bins_pub.txt")
lc = glob.glob(W + "data/inhouse_reductions/HAT-P-12b_MIRI_LRS/mirimage/Stage4_pub/*/ap5_bg11/*LCData.h5")[0]
with h5py.File(lc, "r") as f:
    prod = np.asarray(f["exotic-ld_quad"][()])
sld = StellarLimbDarkening(M_H=0.0, Teff=4650, logg=4.61, ld_model="stagger",
                           ld_data_path=W + "data/reduction_reference_files/exotic_ld_data",
                           interpolate_type="trilinear", verbose=0)
# Eureka! 1.4 takes a bin's band from its lower edge to the next bin's lower edge (reduce.py check_ld_rows)
hi = np.append(bins[1:, 0], bins[-1, 1])
u = np.array([sld.compute_quadratic_ld_coeffs([a * 1e4, b * 1e4], "JWST_MIRI_LRS", mu_min=0.1)
              for a, b in zip(bins[:, 0], hi)])
np.savetxt(OUT + "ld_stagger_u.txt", u, fmt="%.6f")
t = pd.DataFrame({"wave": bins.mean(1), "u1_mps1": prod[:, 0], "u2_mps1": prod[:, 1], "u1_stagger": u[:, 0],
                  "u2_stagger": u[:, 1]})
t.to_csv(OUT + "ld_compare.csv", index=False)
print(t.round(4).to_string(index=False))
