"""Print the BIC of the white-light fits of `ours` (line in time) and `ours_ramp` (line plus exponential ramp).

usage: bic_white.py RUN_DIR FIT

Eureka! 1.4's least-squares output has no BIC (it prints lnprob, which includes the priors, and the reduced
chi-squared), so BIC = -2 lnL + k ln n is computed here from the fit's own table: lnL is the Gaussian
log-likelihood of the kept points with the fitted errors (error multiplier included), k the number of fitted
parameters in the fit table, n the kept points. The survey's rule adds the ramp where BIC(line) - BIC(line + ramp)
exceeds 10.
"""

import csv
import math
import pathlib
import sys

import numpy as np
from astropy.table import Table

SETUPS = ("ours", "ours_ramp")
RULE_THRESHOLD = 10.0  # BIC difference above which the survey's rule adds the ramp (docs: extensive_methods.md)


def say(message: str) -> None:
    """Print one line."""
    print(message)  # noqa: T201


def bic(run: pathlib.Path, setup: str, fit: str) -> tuple[float, int, int, float]:
    """Return BIC, k, n and chi-squared (with the fitted errors) of one setup's white-light fit."""
    folder = next((run / setup / f"{fit}_white").glob("S5_*/ap*_bg*"))
    with next(folder.glob("S5_*_fitparams_white.csv")).open() as f:
        k = sum(1 for _ in csv.DictReader(f))
    table = Table.read(next(folder.glob("S5_*_Table_Save_white.txt")), format="ascii.ecsv")
    data, err, model = (
        np.ma.filled(np.ma.asarray(table[c], dtype=float), np.nan) for c in ("lcdata", "lcerr", "model")
    )
    keep = np.isfinite(data) & np.isfinite(err) & np.isfinite(model)
    resid, sigma = data[keep] - model[keep], err[keep]
    n = int(keep.sum())
    chi2 = float(np.sum((resid / sigma) ** 2))
    lnl = -0.5 * chi2 - float(np.sum(np.log(sigma))) - 0.5 * n * math.log(2 * math.pi)
    return -2 * lnl + k * math.log(n), k, n, chi2


def main() -> None:
    """Print the two BICs and the rule's choice."""
    if len(sys.argv) != 3 or sys.argv[2] not in ("lsq", "short"):
        raise SystemExit(__doc__)
    run, fit = pathlib.Path(sys.argv[1]).resolve(), sys.argv[2]
    result = {s: bic(run, s, fit) for s in SETUPS}
    for setup, (value, k, n, chi2) in result.items():
        say(f"BIC white-light {setup}: {value:.2f}  (k {k}, n {n}, chi2 with fitted errors {chi2:.1f})")
    delta = result["ours"][0] - result["ours_ramp"][0]
    verdict = "adds the ramp" if delta > RULE_THRESHOLD else "keeps the line only"
    say(f"BIC(line) - BIC(line + ramp) = {delta:.2f}; threshold {RULE_THRESHOLD:.0f}: the rule {verdict}")


if __name__ == "__main__":
    main()
