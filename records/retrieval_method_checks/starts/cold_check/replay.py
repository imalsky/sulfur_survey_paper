"""Compute the spot-check record of each saved cold batch with the package's own statistic, and the pooled shift.

usage: replay.py RUN_FILES_DIR ROWS_DIR SEED [SEED ...]
RUN_FILES_DIR holds the saved run's nautilus_posterior.npz, rejected/ and batches.jsonl. Each rows_seed<SEED>.npz in
ROWS_DIR holds the cold solves made for that seed (cold_check.py). The spot-check is run in a folder of links, with
the saved solves in place of the solver; it must draw the saved rows, or this stops.
"""

import json
import pathlib
import sys

import numpy as np

from retrieval_framework import constants, warm_checks
from retrieval_framework.nautilus_report import weights

N_BATCH = 1584
run, rows_dir, seeds = (
    pathlib.Path(sys.argv[1]).resolve(),
    pathlib.Path(sys.argv[2]).resolve(),
    [int(s) for s in sys.argv[3:]],
)
with np.load(run / "nautilus_posterior.npz") as post:
    theta, w = np.asarray(post["theta"], np.float64), weights(post["log_w"])
    names = [str(n) for n in post["param_names"]]
mean = w @ theta
sd = np.sqrt(w @ (theta - mean) ** 2)
pooled = []
for seed in seeds:
    saved = np.load(rows_dir / f"rows_seed{seed}.npz")
    work = rows_dir / f"replay_{seed}"
    work.mkdir(exist_ok=True)
    for name in ("nautilus_posterior.npz", "rejected", "batches.jsonl"):
        if not (work / name).exists():
            (work / name).symlink_to(run / name)

    def cold_log_l(z, saved=saved):
        """Return the saved cold log-likelihoods and frozen flags in place of a solve, after checking the rows match."""
        n = len(saved["posterior_index"])
        assert np.allclose(z[n:], saved["rejected_z"], rtol=0, atol=1e-12), "the rejected rows drawn differ"
        return (
            np.concatenate([saved["log_l_cold"], saved["rejected_log_l_cold"]]),
            np.concatenate([saved["frozen"], np.zeros(len(z) - n, bool)]),
        )

    rec = warm_checks._spot_check(work, cold_log_l, seed, N_BATCH, float("inf"))
    with np.load(work / warm_checks.SPOT_ROWS_FILE) as made:
        assert np.array_equal(made["posterior_index"], saved["posterior_index"]), "the posterior rows drawn differ"
    keys = (
        "posterior_rows",
        "posterior_certified_cold",
        "posterior_not_certified_cold_weight_frac",
        "median_abs_dlog_l",
        "max_abs_dlog_l",
        "worst_mean",
        "worst_mean_shift_sigma",
        "reweight_ess_frac",
        "worst",
        "worst_shift_sigma",
        "rejected_rows",
        "rejected_certified_cold",
        "rejected_above_posterior_1pct",
    )
    print(f"seed {seed}:", json.dumps({k: (round(rec[k], 4) if isinstance(rec[k], float) else rec[k]) for k in keys}))
    for line in rec["warnings"]:
        print("   warning:", line)
    ok = np.isfinite(saved["log_l_cold"])
    dl = saved["log_l_cold"][ok] - saved["log_l_run"][ok]
    th = theta[saved["posterior_index"]][ok]
    rew = np.exp(dl - dl.max())
    print(
        "   mean shift, sigma:",
        {
            n: round(float((rew @ th[:, j] / rew.sum() - th[:, j].mean()) / sd[j]), 3)
            for j, n in enumerate(names)
            if n in constants.SPOT_CHECK_SHIFT_PARAMS
        },
    )
    pooled.append((dl, th))
dl, th = np.concatenate([p[0] for p in pooled]), np.concatenate([p[1] for p in pooled])
rew = np.exp(dl - dl.max())
print(
    f"pooled ({len(dl)} certified rows): mean shift, sigma:",
    {
        n: round(float((rew @ th[:, j] / rew.sum() - th[:, j].mean()) / sd[j]), 3)
        for j, n in enumerate(names)
        if n in constants.SPOT_CHECK_SHIFT_PARAMS
    },
    f"effective share {rew.sum() ** 2 / (rew**2).sum() / len(rew):.3f}; rows with dlogL above 1: {(dl > 1).sum()}, "
    f"above 3: {(dl > 3).sum()}; largest {dl.max():.2f}",
)
