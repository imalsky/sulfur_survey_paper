"""Draw the spectrum each survey retrieval fits, one figure a planet and one colour a mode.

Run: python paper_figures/_build/plot_spectra.py [planet ...]. It writes <planet>_spectrum.png to paper_figures/ and
the same figure as a PDF beside this script. The bins are those of the planet's run file in the vulcan-retrieval
checkout beside this folder, so a mode, detector or wavelength range that is not fitted is not drawn. Depths are as
measured: no offset between modes is removed.
"""

import argparse
import csv
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml
from matplotlib.axes import Axes
from matplotlib.ticker import NullFormatter

BUILD = Path(__file__).resolve().parent
RETRIEVAL = BUILD.parents[2] / "vulcan-retrieval"  # the run files and the bins they fit
PPM = 1e6
MARKER_PT = 3.5
LEGEND_GAP_PX = 10  # clear space kept around the legend
LOG_SPAN = 3.0  # a spectrum whose longest wavelength is this many times its shortest gets a log axis
WAVELENGTH_TICKS = (1.2, 1.5, 2, 3, 4, 5, 7, 10)  # um, on the log axis

# start of a product's file name: legend entry, colour. A mode keeps its colour in every figure.
MODES = {
    "SOSS": ("NIRISS SOSS", "#0072B2"),
    "F322W2": ("NIRCam F322W2", "#D55E00"),
    "F444W": ("NIRCam F444W", "#009E73"),
    "G395H": ("NIRSpec G395H", "#E69F00"),
    "G395M": ("NIRSpec G395M", "#CC79A7"),
    "MIRI_LRS": ("MIRI LRS", "#56B4E9"),
}

# planet: its run file, runs/survey/<name>.yaml
PLANETS = {
    "GJ3470b": "gj3470b_all",
    "HAT-P-1b": "hatp1b_all",
    "HAT-P-11b": "hatp11b_all",
    "HAT-P-12b": "hatp12b_all",
    "HAT-P-26b": "hatp26b_all",
    "HAT-P-30b": "hatp30b_all",
    "HD189733b": "hd189733b_all",
    "HD209458b": "hd209458b_all",
    "LTT9779b": "ltt9779b_all",
    "NGTS-2b": "ngts2b_all",
    "TOI-1130b": "toi1130b_all",
    "TrES-4b": "tres4b_all",
    "WASP-15b": "wasp15b_all",
    "WASP-39b": "wasp39b_all",
    "WASP-80b": "wasp80b_all",
    "WASP-96b": "wasp96b_all",
    "WASP-107b": "wasp107b_all",
    "WASP-166b": "wasp166b_all",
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


def fitted_files(planet: str) -> list[Path]:
    """Return the spectrum tables that the planet's run file fits, cut to the fitted bins by the spec builder."""
    path = RETRIEVAL / "runs/survey" / f"{PLANETS[planet]}.yaml"
    config = yaml.safe_load(path.read_text())["config"]
    return [RETRIEVAL / config["obs_dir"] / name for group in config["combo"] for name in config["obs_products"][group]]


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
    for path in fitted_files(planet):
        label, colour = next(MODES[mode] for mode in MODES if path.name.startswith(mode))
        edges, depth, err = read_spectrum(path)
        wave = edges.mean(axis=0)
        ax.errorbar(
            wave,
            depth,
            yerr=err,
            fmt="o",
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
