"""With and without one gas: python cmp_gas.py CASE GAS"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
case, gas = sys.argv[1:]
a, b = (np.load(HERE / f"{t}_fit.npz", allow_pickle=True) for t in (case, f"{case}_no_{gas}"))
print(case, "bins", int(a["bins"]), "ln Z with", round(float(a["log_z"]), 1), "without", round(float(b["log_z"]), 1))
for tag, z in (("with", a), ("without", b)):
    w = np.exp(z["log_w"] - z["log_w"].max()); w /= w.sum()
    o = np.argsort(z["log_l"]); c = np.cumsum(w[o])
    print(tag, "ESS %.0f" % (1 / (w**2).sum()), "ln L max %.2f, posterior 16/50/84 %%: %s" % (z["log_l"].max(), np.round(np.interp([0.16, 0.5, 0.84], c, z["log_l"][o]), 1)), "KL (information) %.1f" % (w @ z["log_l"] - z["log_z"]))
    for j, k in enumerate(z["names"]):
        i = np.argsort(z["x"][:, j])
        q = np.interp([0.025, 0.16, 0.5, 0.84, 0.975], np.cumsum(w[i]), z["x"][i, j])
        print(f"  {k:10s}", np.round(q, 2), "best", round(float(z["x"][z["log_l"].argmax(), j]), 2))
