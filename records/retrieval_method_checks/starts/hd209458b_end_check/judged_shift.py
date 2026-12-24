"""The end check's shift on HD 209458b if its second solve used the looser floor, estimated from the rows of big.py.

Each row the first solve lost takes the ln L difference (or the loss) of one of the 15 tested rows nearest in Kzz, 400 times.
"""
from pathlib import Path

import numpy as np

W = Path(__file__).resolve().parent
CHK = W.parent / "runs" / "hd209458b_end_check"  # the run's posterior and its check's rows
s, post = np.load(CHK / "spot_check_rows.npz"), np.load(CHK / "nautilus_posterior.npz", allow_pickle=True)
th, first = post["theta"][s["posterior_index"]], np.isfinite(s["log_l_cold"])
z = np.load(W / "big_out.npz", allow_pickle=True)
tested = np.isin(z["kind"], ["lost", "second"])
d_test, ok_test, k_test = (z["L"] - z["L_own"])[tested], (z["ok"] > 0.5)[tested], z["theta"][tested, 2]
w = np.exp(post["log_w"] - post["log_w"].max())
w /= w.sum()
sd = np.sqrt(w @ (post["theta"] - w @ post["theta"]) ** 2)


def shift(d, ok):
    e = np.exp(d[ok] - d[ok].max())
    return (e @ th[ok] / e.sum() - th[ok].mean(0)) / sd


d0 = np.where(first, s["log_l_cold"], s["log_l_cold_second"]) - s["log_l_run"]
ok0 = np.isfinite(d0)
print("parameters", *post["param_names"])
print(f"as run: lost {1 - ok0.mean():.3f}, shift in sigma", np.round(shift(np.where(ok0, d0, 0), ok0), 3))
g, out, lost = np.random.default_rng(1), [], []
for _ in range(400):
    d, ok = np.where(first, d0, 0.0), first.copy()
    for r in np.flatnonzero(np.logical_not(first)):
        j = g.choice(np.argsort(np.abs(k_test - th[r, 2]))[:15])
        d[r], ok[r] = d_test[j], ok_test[j]
    out.append(shift(d, ok))
    lost.append(1 - ok.mean())
out = np.array(out)
print(f"looser floor: lost {np.mean(lost):.3f}, mean shift in sigma", np.round(out.mean(0), 3), f"largest of any try {np.abs(out).max():.3f}")
