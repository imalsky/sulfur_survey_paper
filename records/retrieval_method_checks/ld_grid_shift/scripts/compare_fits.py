"""Compare two finished fits of one planet that differ in their data only.

Use, from vulcan-retrieval: compare_fits.py SURVEY_RUN NEW_RUN
A shift is the difference of the weighted means in the first fit's posterior widths, as in shift_fits.py. S/C is S/O
over C/O. Each fit is also split at COLD_BOTTOM_T_K: below it the chemistry's bottom at 100 bar is not deep enough.
The last lines give the mean ln O/H of each fit in bins of its ln C/O, and its weight in even bins of C/O from the
prior's lower edge, where the prior is flat.
"""

import json
import sys
from pathlib import Path

import numpy as np
from retrieval_framework.constants import COLD_BOTTOM_T_K
from retrieval_framework.nautilus_report import tp_curve, weights

LEVELS = (0.16, 0.5, 0.84)
BOTTOM_BAR = 100.0
SPLIT = ("lnZ", "c_o", "s_o", "ln S/C", "lnKzz")
C_O_EDGES = (-2.6, -2.2, -1.8, -1.4, -1.0, -0.5, 0.0)
MIN_WEIGHT = 0.001  # of a fit, for a bin to be printed
C_O_REFERENCE = 0.549  # C/O at c_o = 0
C_O_STEP, C_O_BINS = 0.025, 6


def quantiles(x, w):
    """Return the weighted quantiles of x at LEVELS."""
    order = np.argsort(x)
    return np.interp(LEVELS, np.cumsum(w[order]) - 0.5 * w[order], x[order])


def moments(x, w):
    """Return the weighted mean and width of x."""
    mean = w @ x
    return mean, np.sqrt(w @ (x - mean) ** 2)


def load(run):
    """Return a finished run's columns by name, weights, temperatures at 100 bar and lower edge of c_o."""
    post = np.load(run / "nautilus_posterior.npz")
    config = json.loads((run / "config.json").read_text())
    certificate = json.loads((run / "nautilus_certificate.json").read_text())
    summary, spot = json.loads((run / "nautilus_summary.json").read_text()), certificate["fit_quality"]["groups"]
    w = weights(post["log_w"])
    keep = w > 0
    names, theta, w = [str(n) for n in post["param_names"]], post["theta"][keep], w[keep]
    columns = dict(zip(names, theta.T, strict=True))
    columns["ln S/C"] = columns["s_o"] - columns["c_o"]
    columns |= {str(n): x for n, x in zip(post["nuisance_names"], post["nuisance"][keep].T, strict=True)}
    bottom = np.array([tp_curve(t, names, config, np.array([BOTTOM_BAR]))[0] for t in theta])
    print(
        f"{run.name}: finished {summary['finished']}, {summary['n_like']} calls, n_eff {summary['n_eff']:.0f}, ln Z "
        f"{summary['logZ_box']:.2f}, best ln L {post['log_l'].max():.2f}; at the best point chi-square "
        + ", ".join(f"{g} {q['chi2']:.1f} for {q['n_bin']} bins" for g, q in spot.items())
        + f"; warnings {summary['spot_check']['warnings'] + certificate['fit_quality']['warnings']}"
    )
    return columns, w, bottom, post["prior_lo"][names.index("c_o")]


(old, w_old, bottom_old, edge), (new, w_new, bottom_new, _) = load(Path(sys.argv[1])), load(Path(sys.argv[2]))
print(f"\n{'':17s}  shift  width   quantiles {LEVELS}: first fit | second fit")
for name, x in old.items():
    (mean, width), (mean_new, width_new) = moments(x, w_old), moments(new[name], w_new)
    print(
        f"{name:17s} {(mean_new - mean) / width:+6.2f} {width_new / width:6.2f}  "
        + " |".join("".join(f"{q:10.4g}" for q in quantiles(*c)) for c in ((x, w_old), (new[name], w_new)))
    )
for label, columns, w, bottom in (("first", old, w_old, bottom_old), ("second", new, w_new, bottom_new)):
    for side, m in (("above", bottom >= COLD_BOTTOM_T_K), ("below", bottom < COLD_BOTTOM_T_K)):
        print(
            f"\n{label} fit, T({BOTTOM_BAR:.0f} bar) {side} {COLD_BOTTOM_T_K:.0f} K: weight {w[m].sum():.3f}; "
            + "; ".join(
                f"{n} " + " ".join(f"{q:.2f}" for q in quantiles(columns[n][m], w[m] / w[m].sum())) for n in SPLIT
            ),
            end="",
        )
print("\n")
for label, columns, w in (("first", old, w_old), ("second", new, w_new)):
    where = np.digitize(columns["c_o"], C_O_EDGES)
    share = np.bincount(where, w, len(C_O_EDGES) + 1)
    mean = np.bincount(where, w * columns["lnZ"], len(C_O_EDGES) + 1) / np.maximum(share, MIN_WEIGHT)
    low = C_O_REFERENCE * np.exp(edge) + C_O_STEP * np.arange(C_O_BINS + 1)
    near = np.histogram(C_O_REFERENCE * np.exp(columns["c_o"]), low, weights=w)[0]
    print(f"{label} fit, weight in {C_O_BINS} bins of C/O from {low[0]:.3f}, each {C_O_STEP} wide: {np.round(near, 3)}")
    print(
        f"{label} fit, mean lnZ (weight) in the bins of c_o cut at {C_O_EDGES}: "
        + ", ".join(f"{m:+.2f} ({s:.3f})" if s > MIN_WEIGHT else "none" for m, s in zip(mean, share, strict=True))
    )
