"""Split the cold spot-check's shift into its parts, from the saved rows of two or more cold batches.

usage: decompose.py RUN_FILES_DIR ROWS_DIR SEED [SEED ...]
Per seed and judged parameter: the shift of the mean from the change in log L alone (the judged statistic, over the
rows certified cold) and from the lost rows alone (certified rows against all drawn rows), in posterior sigma. Then
the tails of L_cold - L_run on both sides, where the lost rows sit, and what rows drawn more than once returned.
"""

import pathlib
import sys

import numpy as np

from retrieval_framework import constants
from retrieval_framework.nautilus_report import weights

run, rows_dir, seeds = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), [int(s) for s in sys.argv[3:]]
with np.load(run / "nautilus_posterior.npz") as post:
    theta, w = np.asarray(post["theta"], np.float64), weights(post["log_w"])
    names = [str(n) for n in post["param_names"]]
mean = w @ theta
sd = np.sqrt(w @ (theta - mean) ** 2)
judged = [j for j, n in enumerate(names) if n in constants.SPOT_CHECK_SHIFT_PARAMS]
saved = {s: dict(np.load(rows_dir / f"rows_seed{s}.npz")) for s in seeds}


def fmt(v):
    """Format the values of v for the judged parameters as one line."""
    return "  ".join(f"{names[j]} {v[j]:+.3f}" for j in judged)


for s, d in saved.items():
    ok = np.isfinite(d["log_l_cold"])
    th, dl = theta[d["posterior_index"]], (d["log_l_cold"] - d["log_l_run"])[ok]
    rew = np.exp(dl - dl.max())
    from_dl = (rew @ th[ok] / rew.sum() - th[ok].mean(0)) / sd
    from_lost = (th[ok].mean(0) - th.mean(0)) / sd
    print(f"seed {s}: lost {np.logical_not(ok).sum()} of {len(ok)}")
    print("   shift from log L alone  :", fmt(from_dl))
    print("   shift from lost rows    :", fmt(from_lost))
    print("   both                    :", fmt(from_dl + from_lost))
    print("   lost rows' mean, sigma from the posterior mean:", fmt((th[np.logical_not(ok)].mean(0) - mean) / sd))
    print(
        f"   L_cold - L_run: median {np.median(dl):+.4f}; cold higher by over 1: {(dl > 1).sum()}, over 3: "
        f"{(dl > 3).sum()}, largest {dl.max():+.2f}; cold lower by over 1: {(dl < -1).sum()}, over 3: "
        f"{(dl < -3).sum()}, largest {dl.min():+.2f}"
    )
    # a row drawn more than once in one batch was solved in separate lanes
    idx = d["posterior_index"]
    split = spread = n_rep = 0
    for i in np.unique(idx):
        m = idx == i
        if m.sum() > 1:
            n_rep += 1
            c = d["log_l_cold"][m]
            split += np.isfinite(c).any() and not np.isfinite(c).all()
            if np.isfinite(c).all():
                spread = max(spread, np.ptp(c))
    print(
        f"   rows drawn more than once: {n_rep}; certified in one lane and lost in another: {split}; largest "
        f"log L spread between lanes {spread:.2e}"
    )

a, b = (saved[s] for s in seeds[:2])
ia, ib = a["posterior_index"], b["posterior_index"]
common = np.intersect1d(ia, ib)
la = np.array([a["log_l_cold"][ia == i][0] for i in common])
lb = np.array([b["log_l_cold"][ib == i][0] for i in common])
fa, fb = np.isfinite(la), np.isfinite(lb)
print(
    f"distinct rows: {len(np.unique(ia))} and {len(np.unique(ib))}; in both draws {len(common)}; posterior rows "
    f"in the file {len(w)} (effective {1 / (w**2).sum():.0f})"
)
print(
    f"   rows in both: certified in both {int((fa & fb).sum())}, "
    f"lost in both {int((np.logical_not(fa) & np.logical_not(fb)).sum())}, "
    f"certified in one only {int((fa ^ fb).sum())}; largest log L difference where both certified "
    f"{np.max(np.abs(la[fa & fb] - lb[fa & fb])):.2e}"
)
for s, d, other in ((seeds[0], a, ib), (seeds[1], b, ia)):
    own = np.logical_not(np.isin(d["posterior_index"], other))
    ok = np.isfinite(d["log_l_cold"]) & own
    dl = (d["log_l_cold"] - d["log_l_run"])[ok]
    th = theta[d["posterior_index"]][ok]
    rew = np.exp(dl - dl.max())
    print(
        f"   seed {s}, rows not in the other draw ({int(own.sum())} drawn, {int(ok.sum())} certified): shift from "
        f"log L alone",
        fmt((rew @ th / rew.sum() - th.mean(0)) / sd),
    )
