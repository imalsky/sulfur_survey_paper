"""Draw each survey planet's in-house transmission spectrum, one figure a planet and one colour a mode.

Run: python paper_figures/_build/plot_spectra.py [planet ...]. It writes <planet>_spectrum.png to paper_figures/ and
the same figure as a PDF beside this script. Depths are as measured: no offset between modes is removed.
"""

import argparse
import csv
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.ticker import NullFormatter

BUILD = Path(__file__).resolve().parent
PAPER = BUILD.parents[1]
REDUCED = PAPER / "data/inhouse_reductions"
PPM = 1e6
MARKER_PT = 3.5
LEGEND_GAP_PX = 10  # clear space kept around the legend
LOG_SPAN = 3.0  # a spectrum whose longest wavelength is this many times its shortest gets a log axis
WAVELENGTH_TICKS = (0.7, 1, 1.5, 2, 3, 4, 5, 7, 10)  # um, on the log axis

# mode: legend entry, colour. A mode keeps its colour in every figure.
MODES = {
    "SOSS": ("NIRISS SOSS", "#0072B2"),
    "F322W2": ("NIRCam F322W2", "#D55E00"),
    "F444W": ("NIRCam F444W", "#009E73"),
    "G395H": ("NIRSpec G395H", "#E69F00"),
    "G395M": ("NIRSpec G395M", "#CC79A7"),
    "MIRI_LRS": ("MIRI LRS", "#56B4E9"),
}

# planet: its visits, as (folder under data/inhouse_reductions, mode)
PLANETS = {
    "GJ3470b": [("GJ3470b_F322W2", "F322W2"), ("GJ3470b_F444W", "F444W")],
    "HAT-P-1b": [("HAT-P-1b", "G395H")],
    "HAT-P-12b": [("HAT-P-12b_SOSS", "SOSS"), ("HAT-P-12b", "G395M"), ("HAT-P-12b_MIRI_LRS", "MIRI_LRS")],
    "HAT-P-26b": [("HAT-P-26b", "G395H")],
    "HAT-P-30b": [("HAT-P-30b", "G395H")],
    "HD189733b": [("HD189733b_F322W2", "F322W2"), ("HD189733b_F444W", "F444W")],
    "HD209458b": [
        ("HD209458b_F322W2", "F322W2"),
        ("HD209458b_F444W", "F444W"),
        ("HD209458b_MIRI_LRS", "MIRI_LRS"),
    ],
    "NGTS-2b": [("NGTS-2b", "G395H")],
    "TOI-1130b": [("TOI-1130b_SOSS", "SOSS"), ("TOI-1130b", "G395H")],
    "WASP-15b": [("WASP-15b", "G395H")],
    "WASP-39b": [
        ("WASP-39b_SOSS", "SOSS"),
        ("WASP-39b_F322W2", "F322W2"),
        ("WASP-39b", "G395H"),
        ("WASP-39b_MIRI_LRS", "MIRI_LRS"),
    ],
    "WASP-80b": [("WASP-80b_F322W2", "F322W2"), ("WASP-80b_F444W", "F444W"), ("WASP-80b_MIRI_LRS", "MIRI_LRS")],
    "WASP-96b": [("WASP-96b_SOSS", "SOSS"), ("WASP-96b", "G395H")],
    "WASP-107b": [
        ("WASP-107b_SOSS", "SOSS"),
        ("WASP-107b_F322W2", "F322W2"),
        ("WASP-107b_F444W", "F444W"),
        ("WASP-107b_G395H", "G395H"),
        ("WASP-107b_MIRI_LRS", "MIRI_LRS"),
    ],
    "WASP-166b": [("WASP-166b_SOSS", "SOSS"), ("WASP-166b", "G395M")],
}

# Reduced but left out of the planet's retrieval (planets.py of the spec builder): (folder, detector or order), legend
NOT_FITTED = {
    ("WASP-107b_SOSS", "ORDER1"): "NIRISS SOSS (not fitted)",
    ("WASP-107b_SOSS", "ORDER2"): "NIRISS SOSS (not fitted)",
    ("WASP-107b_G395H", "NRS2"): "NIRSpec G395H NRS2 (not fitted)",
}


def read_spectrum(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Read a spectrum table.

    Parameters
    ----------
    path : Path
        Table of bins with their radius ratios and errors.

    Returns
    -------
    edges : ndarray [2, nbin]
        Lower and upper bin edges, um.
    depth : ndarray [nbin]
        Transit depth, ppm.
    err : ndarray [2, nbin]
        Lower and upper depth errors, ppm.
    """
    with path.open() as f:
        rows = list(csv.DictReader(f))
    low, high, rp, err_low, err_high = (
        np.array([float(r[k]) for r in rows])
        for k in ("wave_low", "wave_hig", "rp/rs", "rp/rs_err_low", "rp/rs_err_hih")
    )
    return np.array([low, high]), PPM * rp**2, 2 * PPM * rp * np.array([err_low, err_high])


def spectrum_files(visit: str) -> list[tuple[str, Path]]:
    """Return (detector or order, table) of a visit: with the added errors, or the copy made for figures, if any."""
    found = []
    for path in sorted((REDUCED / visit / "spectrum").glob("*_R100.csv")):
        variants = [path.with_name(f"{path.stem}{end}.csv") for end in ("_for_plots", "_total_err")]
        found.append((path.stem.split("_")[-2], next((v for v in variants if v.exists()), path)))
    if not found:
        raise FileNotFoundError(f"no *_R100.csv in {REDUCED / visit / 'spectrum'}: reduce the visit first")
    return found


def place_legend(ax: Axes, wave: np.ndarray, low: np.ndarray, high: np.ndarray) -> None:
    """Put the legend in the corner that covers the fewest error bars (`low` to `high` ppm at `wave` um)."""
    bottom, top = (ax.transData.transform(np.column_stack([wave, end])) for end in (low, high))
    covered = {}
    for corner in ("upper right", "upper left", "lower right", "lower left"):
        box = ax.legend(loc=corner).get_window_extent().padded(LEGEND_GAP_PX)
        inside = (bottom[:, 0] > box.x0) & (bottom[:, 0] < box.x1) & (top[:, 1] > box.y0) & (bottom[:, 1] < box.y1)
        covered[corner] = inside.sum()
    ax.legend(loc=min(covered, key=covered.__getitem__))


def draw(planet: str) -> None:
    """Draw and save one planet's figure."""
    fig, ax = plt.subplots(figsize=(6.5, 6.5))
    all_edges, bars, labels = [], [], set()
    for visit, mode in PLANETS[planet]:
        name, colour = MODES[mode]
        for group, path in spectrum_files(visit):
            label = NOT_FITTED.get((visit, group), name)
            edges, depth, err = read_spectrum(path)
            wave = edges.mean(axis=0)
            ax.errorbar(
                wave,
                depth,
                yerr=err,
                fmt="o" if label == name else "^",
                ms=MARKER_PT,
                color=colour,
                elinewidth=0.8,
                capsize=0,
                label=None if label in labels else label,
            )
            labels.add(label)
            all_edges.append(edges)
            bars.append([wave, depth - err[0], depth + err[1]])
    blue, red = np.min(np.hstack(all_edges)), np.max(np.hstack(all_edges))
    if red > LOG_SPAN * blue:
        ax.set_xscale("log")
        ticks = [t for t in WAVELENGTH_TICKS if blue <= t <= red]
        ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
        ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlim(blue, red)
    ax.set_xlabel(r"wavelength ($\mu$m)")
    ax.set_ylabel("transit depth (ppm)")
    place_legend(ax, *np.hstack(bars))
    fig.savefig(BUILD.parent / f"{planet}_spectrum.png", dpi=300)
    fig.savefig(BUILD / f"{planet}_spectrum.pdf")
    plt.close(fig)


def main() -> None:
    """Draw the planets named on the command line, or all of them."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("planets", nargs="*", metavar="planet", help=f"any of {', '.join(PLANETS)}; none means all")
    args = parser.parse_args()
    unknown = set(args.planets) - set(PLANETS)
    if unknown:
        parser.error(f"unknown planet {', '.join(sorted(unknown))}: choose from {', '.join(PLANETS)}")
    plt.style.use(BUILD / "science.mplstyle")
    for planet in args.planets or PLANETS:
        draw(planet)


if __name__ == "__main__":
    main()
