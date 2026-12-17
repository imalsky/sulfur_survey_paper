"""BIC of two least-squares fits of the same light curves: white-light and every channel.

usage: bic_fits.py STAGE5_DIR_A STAGE5_DIR_B

BIC = -2 lnL + k ln n, as in records/reduction_checks/baseline_miri/bic_white.py: lnL is the Gaussian
log-likelihood of the kept points with the fitted errors (error multiplier included), k the fitted parameters of
the fit table, n the kept points. Prints BIC(A) - BIC(B) for the white-light fit (A's white/ folder) and per
channel; positive means B is preferred. Refuses a pair whose kept points differ.
"""

import csv
import math
import pathlib
import sys

import numpy as np
from astropy.table import Table


def say(message: str) -> None:
    """Print one line."""
    print(message, flush=True)  # noqa: T201


def bic(folder: pathlib.Path, tag: str) -> tuple[float, int, int]:
    """Return BIC, k and n of one fit table (tag: white or chNN) under folder."""
    with next(folder.glob(f"*/S5_*/ap*_bg*/S5_lsq_fitparams_{tag}.csv")).open() as f:
        k = sum(1 for _ in csv.DictReader(f))
    table = Table.read(next(folder.glob(f"*/S5_*/ap*_bg*/S5_*_Table_Save_{tag}.txt")), format="ascii.ecsv")
    data, err, model = (
        np.ma.filled(np.ma.asarray(table[c], dtype=float), np.nan) for c in ("lcdata", "lcerr", "model")
    )
    keep = np.isfinite(data) & np.isfinite(err) & np.isfinite(model)
    n = int(keep.sum())
    chi2 = float(np.sum(((data[keep] - model[keep]) / err[keep]) ** 2))
    lnl = -0.5 * chi2 - float(np.sum(np.log(err[keep]))) - 0.5 * n * math.log(2 * math.pi)
    return -2 * lnl + k * math.log(n), k, n


def main() -> None:
    """Print the BIC differences of the two runs named on the command line."""
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    a, b = map(pathlib.Path, sys.argv[1:])
    tags = ["white"] + [f"ch{i:02d}" for i in range(28)]
    out = []
    for tag in tags:
        (ba, ka, na), (bb, kb, nb) = bic(a, tag), bic(b, tag)
        if na != nb:
            raise ValueError(f"{tag}: kept points differ, {na} against {nb}")
        out.append(ba - bb)
        say(f"{tag:5s} BIC(A) - BIC(B) = {ba - bb:+9.2f}   (k {ka} vs {kb}, n {na})")
    d = np.array(out[1:])
    say(f"channels with BIC(A) - BIC(B) > 10: {int((d > 10).sum())} of 28; < -10: {int((d < -10).sum())}")


if __name__ == "__main__":
    main()
