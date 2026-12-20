"""Apply the pass bar between our own HAT-P-12b MIRI spectra that differ only in the start-of-visit treatment.

Reads lsq_screens_bins.csv (one column per variant, all fitted to the same Stage 4 light curves) and prints the
median |resid| and the fraction beyond 2 sigma of each pair, with sigma = hypot of the two (equal) errors, as in
compare.py.
"""

import csv
import math
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAIRS = [
    ("L_control", "L_t200_lin"),
    ("L_control", "L_t100_lin"),
    ("L_t100_lin", "L_t200_lin"),
    ("L_t200_lin", "L_t300_lin"),
    ("L_t150_lin", "L_t250_lin"),
    ("L_control", "L_noramp"),
    ("L_t200_lin", "L_t200_quad"),
    ("L_t200_lin", "L_t200_lin_ld"),
]


def bar(rows: list[dict], a: str, b: str) -> tuple[float, float]:
    """Return median |resid| / sigma and the fraction beyond 2 sigma after a weighted offset."""
    s = [math.hypot(float(x["e_prod"]), float(x["e_prod"])) for x in rows]
    d = [float(x[a]) - float(x[b]) for x in rows]
    w = [1 / si**2 for si in s]
    off = sum(wi * di for wi, di in zip(w, d)) / sum(w)
    res = [(di - off) / si for di, si in zip(d, s)]
    return statistics.median(abs(r) for r in res), sum(abs(r) > 2 for r in res) / len(res)


def main() -> None:
    """Print the bar for each pair of variants."""
    rows = list(csv.DictReader(open(HERE / "lsq_screens_bins.csv")))
    for a, b in PAIRS:
        m, f = bar(rows, a, b)
        print(f"{a:12s} vs {b:14s} median {m:.3f} beyond2 {f:.2f}")


if __name__ == "__main__":
    main()
