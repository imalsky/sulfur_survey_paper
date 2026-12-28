"""Shift of S/O, S/C and S/H when the eight HSO reactions are added, from draws.csv.

The draws are reweighted by the change in likelihood. The baseline is the cold solve on the fit's own network where one was made
(every draw of WASP-107b and WASP-80b; elsewhere the draws that failed or moved by more than 0.3), else the fit's own value.
"first order" is the covariance of the quantity with the change in ln L. It holds only while ln L changes by less than about 1.

    python read.py > result.txt
"""
import csv
from pathlib import Path

import numpy as np

N_BOOT = 2000
rng = np.random.default_rng(1)
with open(Path(__file__).with_name("draws.csv")) as f:
    table = list(csv.DictReader(f))
print("shift in dex +- bootstrap error (shift over the width of the posterior); n_eff: effective number of draws")
for planet in sorted({r["planet"] for r in table}):
    rows = [r for r in table if r["planet"] == planet]
    good = [r for r in rows if r["lnl_hso_cold"] != "fail"]
    base = [r["lnl_own_network_cold"] if r["lnl_own_network_cold"] not in ("", "fail") else r["lnl_fit"] for r in good]
    change = np.array([float(r["lnl_hso_cold"]) for r in good]) - np.array(base, float)
    weight = np.exp(change - change.max())
    text = f"{planet:10s} solved {len(good)} of {len(rows)}  change in ln L {change.min():+6.2f} to {change.max():+5.2f}  n_eff {weight.sum() ** 2 / (weight @ weight):4.1f}"
    pick = rng.integers(len(good), size=(N_BOOT, len(good)))
    for name in ("so", "sc", "sh"):
        v = np.array([float(r[f"log_{name}"]) for r in good])
        shift = weight @ v / weight.sum() - v.mean()
        error = ((weight[pick] * v[pick]).sum(1) / weight[pick].sum(1) - v[pick].mean(1)).std()
        text += f"  S/{name[1].upper()} {shift:+.3f} +- {error:.3f} ({shift / float(rows[0]['sd_' + name]):+.2f}), first order {np.cov(v, change)[0, 1]:+.3f}"
    print(text)
