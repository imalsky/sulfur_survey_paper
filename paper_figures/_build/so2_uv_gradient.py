"""Compute d ln(SO2) / d ln(stellar flux) of WASP-39b in each wavelength cell of VULCAN 3, for the UV figure.

Run: python paper_figures/_build/so2_uv_gradient.py CACHE_DIR, with the workspace Python (about 45 minutes on 8 CPUs).
It writes so2_uv_gradient.csv beside this script. The gradient is vulcan3's reverse-mode solve at the converged
column, with the photolysis feedback (a change in the gas changes the light below it).
"""
# ruff: noqa: T201 - a script: it reports by printing

import argparse
import csv
import time
from pathlib import Path

import jax.numpy as jnp
import numpy as np
from so2_column import converged_column, report_solve
from vulcan3.steady_state_grad import steady_state_input_sensitivity

BUILD = Path(__file__).resolve().parent
N_SOLVES = 3  # the spread between the solves is the error estimate
BANDS_NM = ((100, 200), (200, 230), (230, 350), (350, 1000))


def bin_edges(wave: np.ndarray) -> np.ndarray:
    """Return the edges [nbin + 1] halfway between the bin centres `wave` [nbin], both in nm."""
    middle = 0.5 * (wave[1:] + wave[:-1])
    return np.concatenate([[wave[0]], middle, [wave[-1]]])


def main() -> None:
    """Converge the column, solve for the gradient, print its sum over wide bands and write it."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache_dir", type=Path, help="folder for JAX's compilation cache")
    column = converged_column(parser.parse_args().cache_dir)
    atm, wave = column.point[3], column.wave
    start = time.time()
    result, info = steady_state_input_sensitivity(
        *column.point,
        jnp.zeros(wave.size),
        lambda ln_flux: (column.rates(ln_flux), atm),
        **column.settings,
        n_solves=N_SOLVES,
    )
    report_solve(start, info)
    gradient = np.asarray(result)
    for low, high in BANDS_NM:
        print(f"{low}-{high} nm: {gradient[(wave >= low) & (wave < high)].sum():+.4f}")
    edges = bin_edges(wave)
    with (BUILD / "so2_uv_gradient.csv").open("w", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(["wave_low_nm", "wave_high_nm", "dln_so2_dln_flux"])
        table.writerows(
            [f"{a:.3f}", f"{b:.3f}", f"{g:.6e}"] for a, b, g in zip(edges[:-1], edges[1:], gradient, strict=True)
        )


if __name__ == "__main__":
    main()
