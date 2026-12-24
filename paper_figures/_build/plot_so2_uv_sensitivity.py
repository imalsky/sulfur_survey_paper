"""Draw how much WASP-39b's SO2 changes for 10% more starlight in each 5 nm of wavelength.

Run: python paper_figures/_build/plot_so2_uv_sensitivity.py. It reads so2_uv_gradient.csv (from so2_uv_gradient.py)
and writes so2_uv_sensitivity.png to paper_figures/ and the same figure as a PDF beside this script. A negative value
means that the light destroys SO2.
"""
# ruff: noqa: T201 - a script: it reports by printing

import csv
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BUILD = Path(__file__).resolve().parent
NAME = "so2_uv_sensitivity"
BIN_EDGES = np.arange(100.0, 351.0, 5.0)  # nm
FLUX_FACTOR = 1.1
MARGIN = 0.05  # of the data's range, so that the caps of the tallest and deepest bins stay clear of the frame


def binned_change() -> np.ndarray:
    """Return the SO2 change in percent for `FLUX_FACTOR` more light in each bin, [nbin]."""
    with (BUILD / "so2_uv_gradient.csv").open() as f:
        rows = list(csv.DictReader(f))
    low, high, gradient = (
        np.array([float(r[k]) for r in rows]) for k in ("wave_low_nm", "wave_high_nm", "dln_so2_dln_flux")
    )
    # The model's 2 nm cells do not line up with the bins, so a cell's gradient is shared by the width in each bin.
    below = np.concatenate([[0.0], np.cumsum(gradient)])
    cumulative = np.interp(BIN_EDGES, np.append(low, high[-1]), below)
    return 100 * (np.exp(np.diff(cumulative) * np.log(FLUX_FACTOR)) - 1)


def main() -> None:
    """Draw the figure and print its values."""
    change = binned_change()
    for start, value in zip(BIN_EDGES[:-1], change, strict=True):
        print(f"{start:.0f} {value:+.4f}")
    plt.style.use(BUILD / "science.mplstyle")
    fig, ax = plt.subplots(figsize=(6.5, 6.5))
    ax.stairs(change, BIN_EDGES, baseline=None, color="#0072B2", lw=1.5)
    margin = MARGIN * np.ptp(change)
    ax.set_xlim(BIN_EDGES[0], BIN_EDGES[-1])
    ax.set_ylim(change.min() - margin, change.max() + margin)
    ax.set_xlabel("stellar wavelength (nm)")
    ax.set_ylabel("SO$_2$ change for 10% more starlight in a 5 nm bin (%)")
    fig.savefig(BUILD.parent / f"{NAME}.png", dpi=300)
    fig.savefig(BUILD / f"{NAME}.pdf")


if __name__ == "__main__":
    main()
