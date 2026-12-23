"""WASP-107b NRS1: the depth against the extraction half-width and against the part of the ramp that is used.

Reads the spectra of a test copy of the reduction (nrs1_test_copy.py): half-widths 3, 4, 6 and 8 with all 20 groups,
and 4 and 6 with groups 1-10 (early) or 11-20 (late). Usage, from the top of the repository:
python <this file> <folder with the *_spec.npz files>
"""

import sys
from pathlib import Path

import numpy as np
from w107_light_curves import binned, depths, fit_terms, load

EDGES_UM = np.append(np.arange(2.8, 3.65, 0.1), 3.7)
folder = Path(sys.argv[1])
nrs1 = load("WASP-107b_G395H", "nrs1", [(0, 1), (803, 840)])
nircam = load("WASP-107b_F322W2", "nrcalong", [(0, 1)])
other, other_cov = depths(nircam, binned(nircam, nircam.flux, EDGES_UM), EDGES_UM)
own, own_cov = depths(nrs1, binned(nrs1, nrs1.flux, EDGES_UM), EDGES_UM)
one = np.ones((len(own), 1))


def compare(label: str, depth: np.ndarray, covariance: np.ndarray) -> None:
    """Print the change from production and the chi-square of F322W2 minus NRS1 after one offset."""
    chi2, offset, _ = fit_terms(other - depth, other_cov + covariance, one)
    residual = (other - depth - offset[0]).round().astype(int)
    print(f"{label:11s} minus production {(depth - own).round().astype(int)}")
    print(f"{'':11s} F322W2 minus it {residual}, chi2 {chi2:.1f} for {len(own) - 1}")


print(f"production errors {np.sqrt(np.diag(own_cov)).round().astype(int)} ppm, steps start at {EDGES_UM[:-1].round(1)}")
compare("production", own, own_cov)
curves = {}
for path in sorted(folder.glob("*_spec.npz")):
    name = path.name.removesuffix("_spec.npz")
    curves[name] = binned(nrs1, np.load(path)["optspec"].astype(float), EDGES_UM)
    compare(name, *depths(nrs1, curves[name], EDGES_UM))
for width in ("hw4", "hw6"):
    change = curves[f"early_{width}"] - curves[f"late_{width}"]
    shift, shift_cov = depths(nrs1, change, EDGES_UM, difference=True)
    chi2, mean, error = fit_terms(shift, shift_cov, one)
    print(
        f"early minus late, {width}: {shift.round().astype(int)} +- {np.sqrt(np.diag(shift_cov)).round().astype(int)}"
    )
    print(f"  mean {mean[0]:+.0f} +- {error[0]:.0f} ppm, chi2 of a constant {chi2:.1f} for {len(shift) - 1}")
    corrected = curves[f"all_{width}"] + change
    compare("low signal", *depths(nrs1, corrected, EDGES_UM))
