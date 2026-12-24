"""Rows of two finished runs' end checks for the test of the looser floor: pick_two.py NAME RUN_DIR LOST SECOND FIRST"""
import sys
from pathlib import Path

import numpy as np

W, name, run = Path(__file__).resolve().parent, sys.argv[1], Path(sys.argv[2])
want = dict(zip(("lost", "second", "first"), map(int, sys.argv[3:6])))
s, post = np.load(run / "spot_check_rows.npz"), np.load(run / "nautilus_posterior.npz", allow_pickle=True)
i = s["posterior_index"]
a, b = np.isfinite(s["log_l_cold"]), np.isfinite(s["log_l_cold_second"])
one = np.zeros(len(i), bool)
one[np.unique(i, return_index=True)[1]] = True
g = np.random.default_rng(7)
sets = {"lost": one & np.logical_not(a | b), "second": one & b, "first": one & a}
print({k: int(v.sum()) for k, v in sets.items()})
picks = {k: g.choice(np.flatnonzero(sets[k]), min(n, int(sets[k].sum())), False) for k, n in want.items()}
pick = np.concatenate(list(picks.values()))
j = i[pick]
kz = 9 + post["theta"][j][:, 2] / np.log(10)
kind = np.repeat(list(picks), [len(v) for v in picks.values()])
for k in picks:
    print(k, (kind == k).sum(), "log10 Kzz", np.round(np.quantile(kz[kind == k], [0, 0.5, 1]), 2))
np.savez(W / f"{name}.npz", index=j, u=post["u"][j], theta=post["theta"][j], run=s["log_l_run"][pick], cold=np.where(a, s["log_l_cold"], s["log_l_cold_second"])[pick], kind=kind)
np.save(W / f"{name}_u.npy", post["u"][j])
