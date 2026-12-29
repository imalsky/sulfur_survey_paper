"""Shift of WASP-80b's ratios under the other stellar files, from the 48 draws. python <this file> DRAWS.csv OUT.csv OUT_DIR
DRAWS.csv: the HSO check's draws (its cold solves of the first 24 on the fit's own light)."""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(sys.argv[3]).resolve()
LN10 = np.log(10)
post = np.load("output/survey/wasp80b_all_nautilus/nautilus_posterior.npz")
names = [str(k) for k in post["param_names"]]
w = np.exp(post["log_w"] - post["log_w"].max())
w /= w.sum()
z, c, s = (post["theta"][:, names.index(k)] / LN10 for k in ("lnZ", "c_o", "s_o"))
x = np.c_[s - c, s, c, z]
sd = np.sqrt(w @ (x - w @ x) ** 2)
draws = np.random.default_rng(0).choice(w.size, 48, p=w)
load = lambda v: {int(r): b for f in sorted((HERE / "out").glob(f"{v}_*.npy")) for r, _, b in np.load(f)}  # noqa: E731
base = load("base")
with open(sys.argv[1]) as f:
    base |= {int(r["row"]): float(r["lnl_own_network_cold"]) for r in csv.DictReader(f) if r["planet"] == "wasp80b" and r["lnl_own_network_cold"] not in ("", "fail")}
new, rng = {v: load(v) for v in ("lo", "gj676a")}, np.random.default_rng(1)
with open(sys.argv[2], "w") as f:
    out = csv.writer(f)
    out.writerow(["row", "log_sc", "log_so", "log_co", "log_oh", "lnl_fit", "lnl_cold", "lnl_lo", "lnl_gj676a"])
    out.writerows([r, *x[r].round(4), *(round(float(v), 3) for v in (post["log_l"][r], base.get(r, np.nan), new["lo"].get(r, np.nan), new["gj676a"].get(r, np.nan)))] for r in draws)
for v, table in new.items():
    good = np.array([r for r in draws if np.isfinite(table.get(r, np.nan)) and np.isfinite(base.get(r, np.nan))])
    d = np.array([table[r] - base[r] for r in good])
    v1 = np.exp(d - d.max())
    v1 /= v1.sum()
    pick, y = rng.integers(len(good), size=(2000, len(good))), x[good]
    a = v1 @ y - y.mean(0)
    e = np.std([(v1[i] @ y[i]) / v1[i].sum() - y[i].mean(0) for i in pick], 0)
    n = 1 / (v1 @ v1)
    span = abs(a[0]) - 2 * e[0], abs(a[0]) + 2 * e[0]
    settled = n >= 15 and not span[0] < 0.5 * sd[0] < span[1]
    print(f"{v:7s} used {len(good)} of 48; ln L change {d.min():+.2f} to {d.max():+.2f}, median {np.median(d):+.2f}; ln of mean ratio {np.log(np.exp(d).mean()):+.2f}; n_eff {n:.1f}; "
          + ", ".join(f"{q} {p:+.3f}+-{b:.3f} ({p / t:+.2f})" for q, p, b, t in zip(("SC", "SO", "CO", "OH"), a, e, sd, strict=True)) + f"; {'settled' if settled else 'NOT SETTLED'}")
