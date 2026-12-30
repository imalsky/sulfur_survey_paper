"""Compare two modes of one planet where their wavelengths overlap, ours and published (WASP-107b, WASP-39b).

Depths are averaged by inverse variance in 0.1 um steps and one constant offset is removed.
Run from the top of the repository.
"""

from pathlib import Path

import numpy as np
import pandas as pd

OURS = Path("data/inhouse_reductions")
PUBLISHED = Path("records/published_spectra/pass_bar_references/WASP-107b")
EDGES_UM = np.arange(2.80, 3.71, 0.10)


def depths(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Return the depth and its error (ppm) in the steps of EDGES_UM."""
    table = pd.read_csv(path)
    ratio = table["rp/rs"].to_numpy()
    depth = 1e6 * ratio**2
    error = 1e6 * ratio * (table["rp/rs_err_low"] + table["rp/rs_err_hih"]).to_numpy()
    step = np.digitize((table["wave_low"] + table["wave_hig"]) / 2, EDGES_UM)
    weight = 1 / error**2
    total = np.array([weight[step == i].sum() for i in range(1, len(EDGES_UM))])
    mean = np.array([(weight * depth)[step == i].sum() for i in range(1, len(EDGES_UM))]) / total
    return mean, total**-0.5


def compare(label: str, nircam: Path, nirspec: Path) -> None:
    """Print the offset, chi-square and residuals of NIRCam minus NIRSpec."""
    (a, a_err), (b, b_err) = depths(nircam), depths(nirspec)
    error = np.hypot(a_err, b_err)
    offset = np.average(a - b, weights=error**-2)
    residual = a - b - offset
    chi2 = ((residual / error) ** 2).sum()
    print(f"{label}: offset {offset:+.0f} ppm, chi2 {chi2:.1f} for {len(residual) - 1}")
    print(f"  residuals {residual.round().astype(int)}, median error {np.median(error):.0f} ppm")


print(f"steps start at {EDGES_UM[:-1].round(1)} um")
for planet, nirspec_visit in (("WASP-107b", "WASP-107b_G395H"), ("WASP-39b", "WASP-39b")):
    compare(
        f"{planet} ours",
        OURS / f"{planet}_F322W2/spectrum/F322W2_NRCALONG_R100_total_err.csv",
        OURS / f"{nirspec_visit}/spectrum/G395H_NRS1_R100.csv",
    )
compare("WASP-107b published", PUBLISHED / "F322W2_Welbanks.csv", PUBLISHED / "G395H_NRS1_Sing.csv")
