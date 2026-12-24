"""Rows of HD 209458b's failed end check for the test of the looser floor: 84 lost twice, 18 certified in the second solve, 18 in the first."""
from pathlib import Path

import numpy as np

W = Path(__file__).resolve().parent
CHK = W.parent / "runs" / "hd209458b_end_check"  # the run's posterior and its check's rows
s, post = np.load(CHK / "spot_check_rows.npz"), np.load(CHK / "nautilus_posterior.npz", allow_pickle=True)
i = s["posterior_index"]
a, b = np.isfinite(s["log_l_cold"]), np.isfinite(s["log_l_cold_second"])
_, u0 = np.unique(i, return_index=True)
one = np.zeros(len(i), bool)
one[u0] = True
g = np.random.default_rng(7)
sets = {"lost": one & np.logical_not(a | b), "second": one & b, "first": one & a}
print({k: int(v.sum()) for k, v in sets.items()})
pick = np.concatenate([g.choice(np.flatnonzero(sets[k]), n, False) for k, n in (("lost", 84), ("second", 18), ("first", 18))])
j = i[pick]
np.savez(W / "big.npz", index=j, u=post["u"][j], theta=post["theta"][j], run=s["log_l_run"][pick], cold=np.where(a, s["log_l_cold"], s["log_l_cold_second"])[pick], kind=np.repeat(["lost", "second", "first"], (84, 18, 18)))
np.save(W / "picked_u.npy", post["u"][j])
