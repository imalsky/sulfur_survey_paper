"""Fit how much of the injected structure, relative to the white-light change, each run returns.

usage: structure_response.py COMPARE_CSV WHITE_EXPECTED_PPM ORIG_SPECTRUM_CSV

Fits recovered - expected = a + k (expected - WHITE_EXPECTED_PPM) over the bins of compare_injection.py's table
(errors from the residual scatter; both runs share their photons). k = 0 when the structure is returned in full;
k < 0 when the reduction pulls it toward the white-light level. Also prints k times each bin's departure from the
median depth of the unchanged spectrum (ORIG_SPECTRUM_CSV), against its bin errors: the size on the real spectrum.
"""

import sys

import numpy as np
import pandas as pd

PPM = 1.0e6


def main() -> None:
    """Print the fit and its size on the unchanged spectrum."""
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    c = pd.read_csv(sys.argv[1])
    x = (c["expected_ppm"] - float(sys.argv[2])).to_numpy()
    y = (c["recovered_ppm"] - c["expected_ppm"]).to_numpy()
    design = np.column_stack([np.ones_like(x), x])
    coef, *_ = np.linalg.lstsq(design, y, rcond=None)
    resid = y - design @ coef
    err = np.sqrt(np.diag(np.sum(resid**2) / (len(y) - 2) * np.linalg.inv(design.T @ design)))
    print(f"bins {len(y)}: intercept {coef[0]:+.2f} +- {err[0]:.2f} ppm, k {coef[1]:+.4f} +- {err[1]:.4f}")
    s = pd.read_csv(sys.argv[3])
    depth = s["rp/rs"].to_numpy() ** 2 * PPM
    sigma = (2 * s["rp/rs"] * 0.5 * (s["rp/rs_err_low"] + s["rp/rs_err_hih"])).to_numpy() * PPM
    effect = coef[1] * (depth - np.median(depth))
    z = effect / sigma
    print(
        f"on the unchanged spectrum: largest {np.abs(effect).max():.1f} ppm, rms {np.sqrt(np.mean(effect**2)):.1f} "
        f"ppm; in bin errors largest {np.abs(z).max():.3f}, rms {np.sqrt(np.mean(z**2)):.3f}"
    )


if __name__ == "__main__":
    main()
