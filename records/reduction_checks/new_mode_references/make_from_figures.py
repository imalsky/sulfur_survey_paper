"""Write pass-bar references from vector figures of an arXiv source, for spectra with no table this machine can fetch.

usage: make_from_figures.py RAW_DIR OUT_DIR   (needs pdftocairo on the PATH)

RAW_DIR is records/published_spectra/raw and OUT_DIR is records/published_spectra/pass_bar_references. Each point of these
figures is two line segments, one along the bin and one along the error, so the bin edges, the depth and the error are
read from the segments' ends. The scale of each axis is the straight line through its major ticks; the script
refuses a figure whose ticks miss that line, whose points do not pair up, or whose bin count is not the paper's.

- HAT-P-11b G395H (Alderson et al. 2026, arXiv:2612.27513): `figs/tspec_allreds_30pix.pdf`, the Eureka! points (red)
  of the two visits.
- LTT 9779b G395H and SOSS (Stamer et al. 2026, arXiv:2609.36206): `NIRISS_NIRSpec_High-Res_ppm_percent.pdf`, the
  blue and the green points. The two SOSS orders share one colour and meet at 0.85 um, the edge of the paper's bands.
"""

import re
import subprocess
import sys
from pathlib import Path
from typing import NamedTuple

import numpy as np
from make_references import PPM, split_at_largest_gap, write_reference

TICK_WIDTH = 0.8  # matplotlib's major-tick line width
TICK_LENGTH = 5.0  # figure units: longer than any tick, shorter than any axis
TICK_TOLERANCE = 0.02  # figure units (1/72 inch): the ticks' largest distance from a straight scale
MAX_BIN_UM = 0.04  # a longer horizontal segment is the legend's
CENTRE_TOLERANCE = 0.05  # figure units: how well a bin's two segments share a centre
SOSS_ORDER_EDGE_UM = 0.85
EDGE_SNAP_FIGURE_UM = 2e-4  # a figure position is good to about 0.01 units, 5e-5 um or better on these axes
LTT9779_BINS = {"G395H_NRS1": 48, "G395H_NRS2": 70, "SOSS_order1": 100, "SOSS_order2": 12}
NUMBER = r"(-?[\d.eE+-]+)"
PATH_RE = re.compile(r'<path style="([^"]*)" d="([^"]*)" transform="matrix\(([^)]*)\)"')


class Segment(NamedTuple):
    """One straight line of the figure: colour as pdftocairo writes it, line width, and its two ends."""

    colour: str
    width: float
    x: tuple[float, float]
    y: tuple[float, float]


def read_segments(pdf: Path) -> list[Segment]:
    """Return every two-point line of a one-page PDF, in the page's own units."""
    svg = subprocess.run(["pdftocairo", "-svg", str(pdf), "-"], check=True, capture_output=True, text=True).stdout
    out = []
    for style, d, matrix in PATH_RE.findall(svg):
        points = [(float(x), float(y)) for x, y in re.findall(rf"[ML] {NUMBER} {NUMBER}", d)]
        colour, width = re.search(r"stroke:rgb\(([^)]*)\)", style), re.search(r"stroke-width:([\d.]+)", style)
        if len(points) != 2 or "C" in d or colour is None or width is None:
            continue
        a, b, c, e, f, g = map(float, matrix.split(","))
        (x0, y0), (x1, y1) = [(a * x + c * y + f, b * x + e * y + g) for x, y in points]
        out.append(Segment(colour.group(1), float(width.group(1)), (x0, x1), (y0, y1)))
    return out


def scale(ticks: list[float], values: list[float], what: str) -> np.ndarray:
    """Straight line from figure position to axis value through the major ticks, as np.polyfit returns it."""
    position = np.array(sorted(set(np.round(ticks, 3))))
    if len(position) != len(values):
        raise ValueError(f"{what}: {len(position)} major ticks at {position}, expected {len(values)}")
    line = np.polyfit(position, values, 1)
    miss = np.max(np.abs(np.polyval(line, position) - values)) / abs(line[0])
    if miss > TICK_TOLERANCE:
        raise ValueError(f"{what}: a tick is {miss:.3f} units off a straight scale")
    return line


def read_points(
    segments: list[Segment],
    marker: tuple[str, float],
    ticks: tuple[list[float], list[float]],
    panel: tuple[float, float],
    what: str,
) -> dict[str, np.ndarray]:
    """Points of one series in one panel, as the rows `write_reference` takes (um and fractional depth).

    `marker` is the colour and line width of the series; `ticks` the values of the major ticks, um from the left and
    ppm from the top; `panel` the panel's range of vertical positions, which grow down the page.
    """
    x_ticks, y_ticks = ticks
    inside = [s for s in segments if min(s.y) >= panel[0] - TICK_LENGTH and max(s.y) <= panel[1] + TICK_LENGTH]
    vertical = [s for s in inside if abs(s.x[0] - s.x[1]) < 1e-3]
    horizontal = [s for s in inside if abs(s.y[0] - s.y[1]) < 1e-3]
    black = [
        s for s in vertical if s.colour == "0%,0%,0%" and s.width == TICK_WIDTH and abs(s.y[0] - s.y[1]) < TICK_LENGTH
    ]
    fx = scale([s.x[0] for s in black], x_ticks, f"{what} x")
    side = [
        s for s in horizontal if s.colour == "0%,0%,0%" and s.width == TICK_WIDTH and abs(s.x[0] - s.x[1]) < TICK_LENGTH
    ]
    fy = scale([s.y[0] for s in side], y_ticks, f"{what} y")

    bars = [s for s in horizontal if (s.colour, s.width) == marker and abs(s.x[0] - s.x[1]) * fx[0] < MAX_BIN_UM]
    bars.sort(key=lambda s: sum(s.x))
    errors = [s for s in segments if (s.colour, s.width) == marker and abs(s.x[0] - s.x[1]) < 1e-3]
    rows = []
    for bar in bars:
        near = [
            e for e in errors if abs(e.x[0] - 0.5 * sum(bar.x)) < CENTRE_TOLERANCE and min(e.y) < bar.y[0] < max(e.y)
        ]
        if len(near) != 1:
            raise ValueError(f"{what}: {len(near)} error bars for the bin at {np.polyval(fx, 0.5 * sum(bar.x)):.4f} um")
        lo, hi = sorted(np.polyval(fx, bar.x))
        low, high = sorted(np.polyval(fy, near[0].y))
        depth = float(np.polyval(fy, bar.y[0]))
        rows.append((lo, hi, depth, 0.5 * (high - low), abs(0.5 * (high + low) - depth)))
    lo, hi, depth, err, skew = np.array(rows).T
    mean = np.average(depth, weights=err**-2.0)
    print(
        f"{what}: weighted mean {mean:.1f} ppm, median error {np.median(err):.1f} ppm, largest skew {np.max(skew):.2f}"
    )
    return {
        "centre": 0.5 * (lo + hi),
        "bandwidth": hi - lo,
        "depth": depth * PPM,
        "err": err * PPM,
        "asymmetric": skew > 1.0,
    }


def main() -> None:
    """Write the references of both papers into OUT_DIR."""
    raw, out = Path(sys.argv[1]), Path(sys.argv[2])

    segments = read_segments(raw / "arxiv_2612.27513_HAT-P-11b/figs/tspec_allreds_30pix.pdf")
    ticks = ([3.0, 3.5, 4.0, 4.5, 5.0], [3600.0, 3500.0, 3400.0, 3300.0, 3200.0])
    for visit, panel in ((1, (7.19, 152.79)), (2, (152.79, 298.40))):
        rows = read_points(segments, ("100%,0%,0%", 1.0), ticks, panel, f"HAT-P-11b visit {visit}")
        for det, part in zip(("NRS1", "NRS2"), split_at_largest_gap(rows), strict=True):
            name = f"G395H_{det}_visit{visit}"
            write_reference(part, "full", out / f"HAT-P-11b/{name}.csv", f"HAT-P-11b {name}", EDGE_SNAP_FIGURE_UM)

    segments = read_segments(raw / "arxiv_2609.36206_LTT9779b/NIRISS_NIRSpec_High-Res_ppm_percent.pdf")
    ticks = ([1.0, 2.0, 3.0, 4.0, 5.0], [2750.0, 2500.0, 2250.0, 2000.0, 1750.0])
    panel = (31.51, 325.33)
    nirspec = read_points(segments, ("0%,0%,100%", 1.5), ticks, panel, "LTT9779b G395H")
    soss = read_points(segments, ("0%,50.195312%,0%", 1.5), ticks, panel, "LTT9779b SOSS")
    parts = {
        **dict(zip(("G395H_NRS1", "G395H_NRS2"), split_at_largest_gap(nirspec), strict=True)),
        "SOSS_order1": {k: v[soss["centre"] > SOSS_ORDER_EDGE_UM] for k, v in soss.items()},
        "SOSS_order2": {k: v[soss["centre"] <= SOSS_ORDER_EDGE_UM] for k, v in soss.items()},
    }
    for name, part in parts.items():
        if len(part["centre"]) != LTT9779_BINS[name]:
            raise ValueError(f"LTT9779b {name}: {len(part['centre'])} bins, the paper has {LTT9779_BINS[name]}")
        write_reference(part, "full", out / f"LTT9779b/{name}_Stamer.csv", f"LTT9779b {name}", EDGE_SNAP_FIGURE_UM)


if __name__ == "__main__":
    main()
