"""Welbanks et al. 2024 record: what limb darkening did its MIRI fit use?

The epf sets limb_dark 'kipping2013' with u1, u2 'fixed', and the ecf gives ld_file LDCoeffs_ATLAS_LRS.txt; the paper
says quadratic coefficients from ATLAS via ExoCTK. Prints the file's first rows read both ways (as quadratic u1, u2
and as Kipping q1, q2 turned into u1, u2) beside our Stage 4 ExoTiC-LD (MPS-ATLAS set 1) quadratic values on the
same bins, and shows how Eureka! 1.4 treats u1, u2 under kipping2013 (the source lines are printed).

usage: python ld_check.py
"""

import inspect

import numpy as np

import eureka.S5_lightcurve_fitting.models.BatmanModels as bmod
from w107lib import WELB, load

ldf = np.loadtxt(WELB / "MIRI_LRS_ECFs/LDCoeffs_ATLAS_LRS.txt")
ours = load()["ld"]  # channels 0-33; Welbanks bin j is our channel j + 1
print("bin  file_a  file_b | as Kipping -> u1    u2  | ours u1   u2")
for j in (0, 5, 10, 15, 20, 25, 30):
    a, b = ldf[j]
    sq = np.sqrt(a)
    print(
        f"{j:3d} {a:7.4f} {b:7.4f} | {2 * sq * b:13.4f} {sq * (1 - 2 * b):6.4f} | {ours[j + 1, 0]:7.4f} "
        f"{ours[j + 1, 1]:6.4f}"
    )
src = inspect.getsource(bmod)
for i, line in enumerate(src.splitlines()):
    if "kipping" in line.lower():
        print(f"BatmanModels.py:{i + 1}: {line.strip()}")
